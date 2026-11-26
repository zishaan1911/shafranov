#include "core/quench.h"

#include "core/dynamics.h"
#include "core/eqdsk.h"
#include "sim/worker.h"

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace shafranov;

namespace {

// Slow to build, so shared by every test case in this file.
const Machine& tcv_machine() {
    static const Machine m = load_machine(SHAFRANOV_DATA_DIR "/tcv");
    return m;
}

const MachineGrid& tcv_grid() {
    static const MachineGrid mg =
        make_machine_grid(tcv_machine(), Grid(65, 129, 0.55, 1.20, -0.80, 0.80));
    return mg;
}

const CircuitModel& tcv_model() {
    static const CircuitModel model = make_circuit_model(tcv_machine(), tcv_grid());
    return model;
}

struct Start {
    Profile profile;
    Equilibrium eq;
    Currents currents;
};

// The inverse solve for the request's shape, from a cold start, vessel currents zero.
Start solve_start(const Request& r) {
    const MachineGrid& mg = tcv_grid();
    Start s;
    s.profile = Profile{r.Ip, r.beta0, 1.0, 2.0, r.R0};
    s.currents.circuits.assign(mg.circuits.size(), 0.0);
    const InitialPlasma initial{r.R0, 0.0, 0.7 * r.a};
    s.eq = solve_equilibrium(mg, s.currents, s.profile, initial, SolveOptions{},
                             shape_feedback(mg, targets_for(r)));
    s.currents.vessel.assign(static_cast<std::size_t>(tcv_model().n_vessel), 0.0);
    return s;
}

Request test_request() {
    Request r;
    r.kappa = 1.45;
    return r;
}

// Every case quenches the same plasma, so solve it once.
const Start& start() {
    static const Start s = solve_start(test_request());
    return s;
}

// Voltages that hold the starting circuit currents: V = R I.
std::vector<double> holding(const Currents& c) {
    const CircuitModel& model = tcv_model();
    std::vector<double> v(c.circuits.size());
    for (std::size_t k = 0; k < v.size(); ++k) {
        v[k] = model.R[static_cast<Eigen::Index>(k)] * c.circuits[k];
    }
    return v;
}

Eigen::VectorXd gather(const Currents& c) {
    const std::size_t nc = c.circuits.size();
    Eigen::VectorXd i(static_cast<Eigen::Index>(nc + c.vessel.size()));
    for (std::size_t k = 0; k < nc; ++k) {
        i[static_cast<Eigen::Index>(k)] = c.circuits[k];
    }
    for (std::size_t k = 0; k < c.vessel.size(); ++k) {
        i[static_cast<Eigen::Index>(nc + k)] = c.vessel[k];
    }
    return i;
}

// Steps a quench of the given duration to its end with holding voltages; returns the final
// vessel current as a fraction of the starting plasma current.
double vessel_fraction(const Start& s, double duration, double step) {
    CurrentQuench q(tcv_grid(), tcv_model(), s.eq, s.currents, duration, step);
    const std::vector<double> hold = holding(s.currents);
    const double ip0 = plasma_current_of(tcv_grid(), s.eq.jphi);
    // The accumulated time can fall one rounding error short of duration, hence the margin.
    const int max_steps = static_cast<int>(duration / step) + 2;
    for (int k = 0; k < max_steps && !q.over(); ++k) {
        q.step(hold);
    }
    return vessel_current(q.currents()) / ip0;
}

} // namespace

TEST_CASE("the plasma current and area follow from the current density") {
    const Request r = test_request();
    const Start& s = start();
    CHECK(plasma_current_of(tcv_grid(), s.eq.jphi) == doctest::Approx(r.Ip).epsilon(1e-9));
    const double area = plasma_area(tcv_grid(), s.eq.jphi);
    MESSAGE("plasma area " << area << " m^2");
    CHECK(area > 0.1);
    CHECK(area < 0.3);
}

TEST_CASE("the plasma current falls linearly to zero over the duration") {
    const Start& s = start();
    const double ip0 = plasma_current_of(tcv_grid(), s.eq.jphi);
    CurrentQuench q(tcv_grid(), tcv_model(), s.eq, s.currents, 1e-3, 1e-5);
    const std::vector<double> hold = holding(s.currents);
    CHECK(q.ip() == doctest::Approx(ip0).epsilon(1e-9));
    for (int k = 0; k < 50; ++k) {
        q.step(hold);
    }
    CHECK(q.ip() == doctest::Approx(0.5 * ip0).epsilon(1e-9));
    for (int k = 0; k < 50; ++k) {
        q.step(hold);
    }
    // Summing 100 steps of 1e-5 can land a rounding error below 1e-3: allow one more step.
    if (!q.over()) {
        q.step(hold);
    }
    CHECK(q.over());
    CHECK(q.ip() == 0.0);
}

TEST_CASE("a quench step conserves flux linkage") {
    const Start& s = start();
    const CircuitModel& model = tcv_model();
    const double step = 1e-5;
    CurrentQuench q(tcv_grid(), model, s.eq, s.currents, 1e-3, step);
    const double ip0 = q.ip();
    const std::vector<double> v = holding(s.currents);

    const Eigen::VectorXd i_old = gather(q.currents());
    const double f_old = q.ip() / ip0;
    q.step(v);
    const Eigen::VectorXd i_new = gather(q.currents());
    const double f_new = q.ip() / ip0;

    Eigen::VectorXd volts = Eigen::VectorXd::Zero(i_old.size());
    for (std::size_t k = 0; k < v.size(); ++k) {
        volts[static_cast<Eigen::Index>(k)] = v[k];
    }
    const Eigen::VectorXd phi0 = plasma_linkage(tcv_grid(), s.eq.jphi);
    const Eigen::VectorXd residual = model.M * (i_new - i_old) +
                                     step * (model.R.cwiseProduct(i_new) - volts) +
                                     (f_new - f_old) * phi0;
    CHECK(residual.cwiseAbs().maxCoeff() < 1e-9 * (model.M * i_old).cwiseAbs().maxCoeff());
}

TEST_CASE("the equilibrium of a quench starts as the lost plasma and ends without current") {
    const Start& s = start();
    CurrentQuench q(tcv_grid(), tcv_model(), s.eq, s.currents, 1e-3, 1e-5);
    const Equilibrium at_start = q.equilibrium();
    const double span = std::abs(s.eq.topology.axis.psi - s.eq.topology.psi_bndry);
    double worst = 0.0;
    for (std::size_t k = 0; k < s.eq.psi.size(); ++k) {
        worst = std::max(worst, std::abs(at_start.psi[k] - s.eq.psi[k]));
    }
    CHECK(worst < 1e-6 * span);

    const std::vector<double> hold = holding(s.currents);
    for (int k = 0; k < 101 && !q.over(); ++k) {
        q.step(hold);
    }
    REQUIRE(q.over());
    const Equilibrium at_end = q.equilibrium();
    for (const double j : at_end.jphi) {
        CHECK(j == 0.0);
    }
    CHECK(at_end.topology.xpoints.empty());
}

TEST_CASE("the vessel takes up the plasma current in a fast quench") {
    const Start& s = start();
    const double area = plasma_area(tcv_grid(), s.eq.jphi);
    const double ratio = vessel_fraction(s, quench_time_per_area * area, 1e-5);
    MESSAGE("vessel current / Ip0 after a fast quench: " << ratio);
    // Far faster than the vessel's 13 ms decay, so flux is nearly conserved: the close-fitting
    // vessel takes up almost all of Ip (0.954 here), with the sign of Ip.
    CHECK(ratio > 0.9);
    CHECK(ratio < 1.0);
}

TEST_CASE("a slower quench gives the vessel time to lose what it picks up") {
    const Start& s = start();
    const double area = plasma_area(tcv_grid(), s.eq.jphi);
    const double fast = vessel_fraction(s, quench_time_per_area * area, 1e-5);
    const double slow = vessel_fraction(s, 30e-3, 1e-4);
    MESSAGE("vessel current / Ip0: fast " << fast << ", slow " << slow);
    CHECK(slow > 0.0);
    CHECK(slow < 0.5 * fast); // 0.10 against 0.95
}
