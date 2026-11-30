/// \file event_driven.hpp
/// \brief Event-driven single-particle model of Bruno et al. (2003), without Box2D.
///
/// A diagnostic reference for the validation against Bruno et al. (2003), not the production model. The grain is a disk of
/// diameter d = 1 that does not rotate. It flies on exact parabolas under g = 1 between
/// instantaneous collisions with fixed obstacles of infinite mass. A collision keeps a fraction
/// e_t of the tangential velocity and reverses the normal one with a factor e_n:
/// v' = -e_n v_n n + e_t v_t t. Contact means a centre distance of R + 1/2. The grains do not
/// interact (dilute mode).
///
/// Inelastic collapse. On the upper half of an obstacle the bounces shrink geometrically. When the
/// incoming normal speed drops below v_stick, the grain stops bouncing and slides on the obstacle
/// without friction (the model has no friction apart from e_t). It leaves where the normal force
/// vanishes. This rule is ours: their paper does not say how they treat it.
///
/// Geometry and sampling are those of the Box2D simulator (board_builder.hpp):
///  - the band spans [exit_zone a, exit_zone a + Ly], with a = rho_O^(-1/2);
///  - grains start from rest at y = band_top + entry_zone a - 1/2;
///  - x is drawn from the same random sequence as the dilute injector;
///  - dx and t are recorded where y first drops below band_top - depth;
///  - a grain exits when y < 0.
/// Times and positions of all events are exact, up to the root finder; Box2D, in contrast,
/// samples at the end of each step. Only periodic_x boundaries are supported.

#pragma once

#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "obstacles_io.hpp"
#include "params.hpp"
#include "random.hpp"
#include "trajectory_io.hpp"

namespace hg {

/// Collision rule of the event-driven model.
struct EventModel {
    double e_n = 0.35;     ///< Normal restitution
    double e_t = 0.7;      ///< Fraction of the tangential velocity kept (negative: reversed)
    /// Incoming normal speed below which the grain slides instead of bouncing. Not below 1e-6: the
    /// bounce height v^2 / 2 must stay well above the double resolution of the contact distance
    /// (at 1e-7 some flights already end inside the obstacle, which EventSummary::overlaps counts).
    double v_stick = 1e-5;
};

/// One collision (a bounce, or the start of a slide), in the columns of the Box2D collision record.
struct EventCollision {
    int grain = 0;
    int obstacle = 0;   ///< Index in the obstacle file
    double t = 0.0;
    double x = 0.0, y = 0.0;    ///< Grain centre at contact (x unwrapped)
    double rx = 0.0, ry = 0.0;  ///< Grain centre minus obstacle centre
    double vx_in = 0.0, vy_in = 0.0, vx_out = 0.0, vy_out = 0.0;
    bool slide = false;         ///< The grain stuck and slid on the obstacle after this collision
};

/// Totals of a run.
struct EventSummary {
    int exited = 0;
    int trapped = 0;
    long long collisions = 0;
    long long slides = 0;
    long long overlaps = 0;  ///< Flights that ended inside an obstacle (missed collisions); must be 0
    double t_end = 0.0;  ///< Latest exit time (or max_time if a grain was trapped)
};

/// Result of a run: one row per grain, in grain order.
struct EventRun {
    std::vector<TrajectoryRow> trajectories;
    std::vector<EventCollision> collisions;  ///< Empty unless requested
    EventSummary summary;
};

/// First time in (a, b] at which f(t) = sum_k c[k] t^k goes from positive to non-positive (the
/// grain enters the contact circle), or +inf. Grazing contacts, which touch the circle without
/// crossing it, are not collisions. For the quartics of a parabola against a circle (c[4] != 0).
[[nodiscard]] double first_entry(const std::array<double, 5>& c, double a, double b);

/// Frictionless slide on a circle of radius s under g = 1. phi is the angle from the upward
/// vertical, positive towards +x; u = s dphi/dt. The grain leaves where the normal force
/// cos(phi) - u^2 / s vanishes. Returns the angle and speed there and the time taken.
struct SlideEnd {
    double phi = 0.0;
    double u = 0.0;
    double time = 0.0;
};
[[nodiscard]] SlideEnd slide_on_circle(double s, double phi0, double u0);

/// The board: obstacles in world coordinates, with a cell grid for the collision search.
class EventBoard {
public:
    EventBoard(const Params& p, const Obstacles& obs);

    /// Runs grain `id` from (x, y) at rest at t = 0 until it exits or reaches p.max_time.
    /// Appends its collisions to `log` if it is not null.
    [[nodiscard]] TrajectoryRow run_grain(int id, double x, double y, const EventModel& m,
                                          std::vector<EventCollision>* log, EventSummary& s) const;

    [[nodiscard]] double band_bottom() const { return band_bottom_; }
    [[nodiscard]] double band_top() const { return band_top_; }
    [[nodiscard]] double y_inject() const { return y_inject_; }
    [[nodiscard]] double contact_radius() const { return sigma_; }

private:
    const Params& p_;
    double Lx_ = 0.0, band_bottom_ = 0.0, band_top_ = 0.0, y_inject_ = 0.0, sigma_ = 0.0;
    double hx_ = 0.0, hy_ = 0.0;
    int nx_ = 0, ny_ = 0;
    std::vector<Point> centres_;               ///< World coordinates
    std::vector<std::vector<int>> cells_;      ///< Obstacle indices per cell, ix + nx * iy
    mutable std::vector<std::array<double, 5>> cand_;  ///< Scratch: the candidates of one flight
};

/// Injection abscissae of the dilute protocol, the same sequence as the Box2D injector draws
/// with the same seed (injector.cpp).
[[nodiscard]] std::vector<double> event_injection_x(const Params& p, double Lx);

/// Runs every grain of p (dilute mode) with the model m.
[[nodiscard]] EventRun run_event_driven(const Params& p, const Obstacles& obs, const EventModel& m,
                                        bool log_collisions);

/// Writes the trajectory file in the format of the Box2D simulator (trajectory_io.hpp), with the
/// model in the header. `provenance` holds the program, git and parameter lines.
void write_event_trajectories(const std::string& path, const EventRun& run, const Params& p, const Obstacles& obs,
                              const EventModel& m, const std::string& provenance);

/// Writes the collision record in the columns of the Box2D one (scripts/g1_collisions.py reads
/// both). step_begin = step_end = t / time_step; w = 0; impulse = (1 + e_n) |v_n|; sep_min = 0.
void write_event_collisions(const std::string& path, const EventRun& run, const Params& p, const Obstacles& obs,
                            const EventModel& m, const std::string& provenance);

}  // namespace hg
