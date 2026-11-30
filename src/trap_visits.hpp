/// \file trap_visits.hpp
/// \brief Record of the visits of grains to the V traps of an arrangement (no Box2D).
///
/// A trap site is the rest point of a grain on two obstacles (array_structure.hpp, v_traps). A visit
/// starts at the first step in which the centre of a grain is within `radius` of a site, and ends at
/// the first step in which it is not. It records the grain state at the start (position relative to
/// the site, velocity) and the time of the end (NaN if the grain never left). A grain that is
/// trapped (still inside after max_time) captured at a site when its final position is within
/// `capture_tol` of it; that visit is the capture. Observing never changes the dynamics.

#pragma once

#include <limits>
#include <vector>

#include "obstacles_io.hpp"

namespace hg {

struct TrapSite {
    double x = 0.0, y = 0.0;  ///< Rest point of the grain centre, x in [0, Lx)
};

struct TrapVisit {
    int grain = 0;
    int site = 0;                ///< Index in the site list
    double t_in = 0.0;           ///< Since injection
    double dx = 0.0, dy = 0.0;   ///< Grain minus site at the start of the visit (x by minimum image)
    double vx = 0.0, vy = 0.0;   ///< Grain velocity at the start of the visit
    double t_out = std::numeric_limits<double>::quiet_NaN();  ///< NaN: the grain stayed (captured)
    bool captured = false;
};

/// The V traps of an arrangement for grains of diameter `grain` (array_structure.hpp, v_traps), as rest
/// points of the grain centre; y_shift is added to y (the world frame of the simulator).
[[nodiscard]] std::vector<TrapSite> trap_sites(const Obstacles& obs, double grain, double y_shift);

class TrapVisitRecorder {
public:
    /// Sites with x in [0, Lx); periodic_x: minimum image in x.
    TrapVisitRecorder(std::vector<TrapSite> sites, double Lx, bool periodic_x, double radius,
                      double capture_tol = 0.02);

    /// State of an alive grain after a step (t since its injection). Call once per step.
    void observe(int grain, double t, double x, double y, double vx, double vy);
    /// The grain leaves the run (exited, or trapped at (x, y)). Closes its open visits.
    void finish(int grain, double t, double x, double y, bool trapped);

    [[nodiscard]] const std::vector<TrapSite>& sites() const { return sites_; }
    [[nodiscard]] const std::vector<TrapVisit>& visits() const { return visits_; }
    [[nodiscard]] double radius() const { return radius_; }

private:
    [[nodiscard]] double dx_(double a, double b) const;
    std::vector<TrapSite> sites_;
    double Lx_, radius_, tol_;
    bool periodic_;
    int ncx_ = 1, ncy_ = 1;
    double y0_ = 0.0, cw_ = 1.0, ch_ = 1.0;
    std::vector<std::vector<int>> cells_;
    std::vector<std::vector<int>> open_;   ///< Per grain id: indices into visits_ of its open visits
    std::vector<TrapVisit> visits_;
};

}  // namespace hg
