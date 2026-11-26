#include "core/quench.h"

#include "core/dynamics.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>

namespace shafranov {

double plasma_area(const MachineGrid& mg, const std::vector<double>& jphi) {
    std::size_t count = 0;
    for (const double j : jphi) {
        if (j != 0.0) {
            ++count;
        }
    }
    return static_cast<double>(count) * mg.grid.dR() * mg.grid.dZ();
}

double plasma_current_of(const MachineGrid& mg, const std::vector<double>& jphi) {
    double sum = 0.0;
    for (const double j : jphi) {
        sum += j;
    }
    return sum * mg.grid.dR() * mg.grid.dZ();
}

double vessel_current(const Currents& c) {
    double sum = 0.0;
    for (const double i : c.vessel) {
        sum += i;
    }
    return sum;
}

CurrentQuench::CurrentQuench(const MachineGrid& mg, const CircuitModel& model,
                             const Equilibrium& last, const Currents& currents, double duration,
                             double dt)
    : mg_(mg), model_(model), last_(last), currents_(currents), duration_(duration), dt_(dt) {
    if (duration <= 0.0 || dt <= 0.0) {
        throw std::invalid_argument("CurrentQuench: duration and dt must be positive");
    }
    if (currents_.vessel.empty()) {
        currents_.vessel.assign(static_cast<std::size_t>(model.n_vessel), 0.0);
    }
    if (currents_.circuits.size() != static_cast<std::size_t>(model.n_circuits) ||
        currents_.vessel.size() != static_cast<std::size_t>(model.n_vessel) ||
        mg.circuit_psi.size() != static_cast<std::size_t>(model.n_circuits) ||
        mg.vessel_psi.size() != static_cast<std::size_t>(model.n_vessel) ||
        last_.jphi.size() != static_cast<std::size_t>(mg.grid.size())) {
        throw std::invalid_argument("CurrentQuench: size mismatch between grid, model, currents");
    }
    phi0_ = plasma_linkage(mg_, last_.jphi);
    Eigen::MatrixXd a = model_.M;
    a.diagonal() += dt_ * model_.R;
    lhs_.compute(a);
    if (lhs_.info() != Eigen::Success) {
        throw std::runtime_error("CurrentQuench: M + dt R is not positive definite");
    }
}

double CurrentQuench::fraction(double t) const {
    return std::max(0.0, 1.0 - t / duration_);
}

double CurrentQuench::ip() const {
    return plasma_current_of(mg_, last_.jphi) * fraction(time_);
}

void CurrentQuench::step(const std::vector<double>& voltages) {
    if (voltages.size() != static_cast<std::size_t>(model_.n_circuits)) {
        throw std::invalid_argument("CurrentQuench::step needs one voltage per circuit");
    }
    const std::size_t nc = static_cast<std::size_t>(model_.n_circuits);
    const std::size_t nv = static_cast<std::size_t>(model_.n_vessel);
    const double h = dt_;

    Eigen::VectorXd i_old(static_cast<Eigen::Index>(nc + nv));
    for (std::size_t c = 0; c < nc; ++c) {
        i_old[static_cast<Eigen::Index>(c)] = currents_.circuits[c];
    }
    for (std::size_t v = 0; v < nv; ++v) {
        i_old[static_cast<Eigen::Index>(nc + v)] = currents_.vessel[v];
    }

    Eigen::VectorXd drive = Eigen::VectorXd::Zero(i_old.size());
    for (std::size_t c = 0; c < nc; ++c) {
        drive[static_cast<Eigen::Index>(c)] = h * voltages[c];
    }
    const double d_fraction = fraction(time_ + h) - fraction(time_);
    const Eigen::VectorXd i_new = lhs_.solve(model_.M * i_old + drive - d_fraction * phi0_);

    for (std::size_t c = 0; c < nc; ++c) {
        currents_.circuits[c] = i_new[static_cast<Eigen::Index>(c)];
    }
    for (std::size_t v = 0; v < nv; ++v) {
        currents_.vessel[v] = i_new[static_cast<Eigen::Index>(nc + v)];
    }
    time_ += h;
}

Equilibrium CurrentQuench::equilibrium() const {
    Equilibrium eq = last_;
    const double f = fraction(time_);
    const std::size_t n = eq.jphi.size();
    for (std::size_t k = 0; k < n; ++k) {
        eq.jphi[k] *= f;
        eq.psi_plasma[k] *= f;
    }
    eq.psi.assign(n, 0.0);
    for (std::size_t c = 0; c < currents_.circuits.size(); ++c) {
        for (std::size_t k = 0; k < n; ++k) {
            eq.psi[k] += currents_.circuits[c] * mg_.circuit_psi[c][k];
        }
    }
    for (std::size_t v = 0; v < currents_.vessel.size(); ++v) {
        for (std::size_t k = 0; k < n; ++k) {
            eq.psi[k] += currents_.vessel[v] * mg_.vessel_psi[v][k];
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        eq.psi[k] += eq.psi_plasma[k];
    }
    eq.topology.xpoints.clear();
    return eq;
}

} // namespace shafranov
