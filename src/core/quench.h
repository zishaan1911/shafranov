#pragma once

#include "core/circuits.h"
#include "core/equilibrium.h"

#include <Eigen/Dense>

#include <vector>

namespace shafranov {

// Fastest current quenches seen across tokamaks of aspect ratio 2.5-3.5, normalised to the
// pre-disruption plasma cross-section: the ITPA disruption database's lower bound on the
// 80%-20% quench time extrapolated to 100%-0 (/0.6), 1.7 ms/m^2 (Wesley et al., IAEA FEC 2010,
// ITR/P1-26; database: Eidietis et al., Nucl. Fusion 55 (2015) 063030).
constexpr double quench_time_per_area = 1.7e-3; // s/m^2

// Plasma cross-section (m^2): the area of the grid cells that carry current.
double plasma_area(const MachineGrid& mg, const std::vector<double>& jphi);

// Plasma current (A): the sum of jphi over the grid times the cell area.
double plasma_current_of(const MachineGrid& mg, const std::vector<double>& jphi);

// Net toroidal current (A) in the vessel filaments.
double vessel_current(const Currents& c);

// The current quench after a disruption. The plasma current keeps the distribution it had when
// the plasma was lost and falls linearly to zero over `duration`,
//   Ip(t) = Ip0 max(0, 1 - t / duration),
// while the conductors follow the same backward-Euler step as Simulation, now linear:
//   (M + dt R) I_new = M I_old + dt V - (Phi_new - Phi_old),   Phi(t) = (Ip(t) / Ip0) Phi0,
// with Phi0 = plasma_linkage of the lost plasma. The vessel takes up the current the plasma loses.
// shortcut: the current channel neither moves nor shrinks during the quench, and the thermal
// quench before it is not modelled (in a massless plasma it changes the profile, not the
// current); a moving, shrinking channel comes when wall forces need it.
class CurrentQuench {
public:
    // last: the last good equilibrium; currents: the conductor currents then (vessel empty =
    // zeros); duration and dt in s.
    CurrentQuench(const MachineGrid& mg, const CircuitModel& model, const Equilibrium& last,
                  const Currents& currents, double duration, double dt);

    // Advances one step of dt with the given circuit voltages (size n_circuits).
    void step(const std::vector<double>& voltages);

    double time() const { return time_; } // since the quench began (s)
    double ip() const;                    // plasma current now (A)
    bool over() const { return time_ >= duration_; }
    double duration() const { return duration_; }
    double dt() const { return dt_; }
    const Currents& currents() const { return currents_; }

    // The state now as an Equilibrium: jphi and psi_plasma of the lost plasma scaled by
    // Ip / Ip0, psi = conductor flux (circuit_psi, vessel_psi) + psi_plasma, and the topology of
    // the moment of loss with its X-points removed (there is no separatrix any more).
    Equilibrium equilibrium() const;

private:
    double fraction(double t) const; // Ip(t) / Ip0

    const MachineGrid& mg_;
    const CircuitModel& model_;
    Equilibrium last_;
    Currents currents_;
    Eigen::VectorXd phi0_; // plasma flux linkage with each conductor at the moment of loss
    Eigen::LLT<Eigen::MatrixXd> lhs_; // M + dt R
    double duration_;
    double dt_;
    double time_ = 0.0;
};

} // namespace shafranov
