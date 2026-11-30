/// \file calibration.hpp
/// \brief Effective restitution of a grain–obstacle collision in Box2D.
///
/// With soft-step contacts the coefficient Box2D actually produces need not equal the prescribed
/// one: restitution_threshold suppresses slow bounces, and contact_hertz, contact_damping_ratio,
/// contact_speed and the number of substeps change the energy of the collision. This module
/// measures it, with the solver settings of a real run, so that the value can be tabulated and a
/// 2 % acceptance criterion tested.

#pragma once

#include <string>
#include <vector>

#include "params.hpp"
#include "species.hpp"

namespace hg {

/// One measured collision.
struct Collision {
    double speed = 0.0;           ///< Impact speed |v|
    double impact = 0.0;          ///< Impact parameter, as a fraction of R + d/2 (0: head-on)
    double vn_in = 0.0;           ///< Normal velocity before (negative: approaching)
    double vn_out = 0.0;          ///< Normal velocity after
    double vt_in = 0.0;           ///< Tangential velocity before
    double vt_out = 0.0;          ///< Tangential velocity after (centre of mass)
    double e_normal = 0.0;        ///< -vn_out / vn_in, along the geometric normal at first contact
    double e_solver = 0.0;        ///< Same, along the normal of Box2D's manifold at the hit step
    double normal_tilt = 0.0;     ///< Angle between the two normals, radians
    double min_distance = 0.0;    ///< Smallest centre distance; < R + d/2 means overlap
    int contact_steps = 0;        ///< Steps with the shapes closer than R + d/2 + linear slop
    bool separated = false;       ///< The grain left the obstacle before the step limit
};

/// Shoots one grain (d = 1, m = 1) at a static obstacle of radius `R` at rest at the origin, with
/// no gravity, using the contact coefficients and solver settings of `p`. The normal is the line of
/// centres at first contact (the path is straight).
[[nodiscard]] Collision measure_collision(const Params& p, double R, double speed, double impact = 0.0);

/// Restitution felt by a uniform flux of grains: <vn_out> / <-vn_in> over `n_impacts` impact
/// parameters evenly spread in [0, 1). This is the quantity the 2 % acceptance criterion applies to;
/// single grazing impacts are much less accurate, but carry little normal momentum.
[[nodiscard]] double beam_restitution(const Params& p, double R, double speed, int n_impacts = 40);

/// One measured collision between two grains.
struct GrainCollision {
    double speed = 0.0;        ///< Impact speed of grain a against grain b at rest
    double impact = 0.0;       ///< Impact parameter as a fraction of the contact distance (0: head-on)
    double e_prescribed = 0.0; ///< Prescribed restitution of the pair (mean of the two species' grain values)
    double e_normal = 0.0;     ///< -(relative normal velocity after) / (before), along the line of centres at first contact
    double e_solver = 0.0;     ///< Same, along Box2D's manifold normal at the hit step
    double vt_in = 0.0;        ///< Relative tangential velocity before
    double vt_out = 0.0;       ///< After
    double momentum_error = 0.0;  ///< |change of the total momentum| / initial |momentum| (should be ~1e-7)
    bool separated = false;
};

/// Shoots grain `a` at speed `speed` at grain `b` at rest, with no gravity and the solver settings and grain-grain
/// coefficients of `p` (those of the species when the run has per-species coefficients).
[[nodiscard]] GrainCollision measure_grain_collision(const Params& p, const Species& a, const Species& b, double speed,
                                                     double impact = 0.0);

/// Restitution felt by a uniform beam, <vn_out> / <-vn_in> over `n_impacts` impact parameters in [0, 1).
[[nodiscard]] double grain_beam_restitution(const Params& p, const Species& a, const Species& b, double speed, int n_impacts = 40);

/// Table of grain-grain collisions over `speeds` and `impacts`, in the format of restitution_table.
[[nodiscard]] std::string grain_restitution_table(const Params& p, const Species& a, const Species& b,
                                                  const std::vector<double>& speeds, const std::vector<double>& impacts);

/// Table of collisions over `speeds` and `impacts`, as text with one header line per setting.
[[nodiscard]] std::string restitution_table(const Params& p, double R, const std::vector<double>& speeds,
                                            const std::vector<double>& impacts);

}  // namespace hg
