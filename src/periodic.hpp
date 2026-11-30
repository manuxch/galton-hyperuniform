/// \file periodic.hpp
/// \brief Periodic boundary in x for the grains.
///
/// A grain whose centre leaves [0, Lx) is moved by ±Lx. b2Body_SetTransform keeps the linear and
/// angular velocity, so momentum and energy are unchanged by the jump. The obstacles near the
/// edges have ghost images (board_builder.hpp), so the grain feels the same neighbourhood on
/// both sides.
///
/// The jump is **deferred while the grain touches anything**: moving a body in contact destroys
/// the contact and recreates it against the image without its history (warm-starting impulses,
/// accumulated friction), which visibly changes oblique and rolling contacts. A grain may therefore
/// sit up to k_wrap_slack outside [0, Lx); the ghost images extend that far, and positions must be
/// reduced modulo Lx wherever they are recorded. Beyond the slack the jump is forced.

#pragma once

#include <box2d/box2d.h>

namespace hg {

/// How far outside [0, Lx) a grain in contact may stay before the jump is forced.
inline constexpr double k_wrap_slack = 1.0;

enum class Wrap {
    None,      ///< Inside [0, Lx)
    Wrapped,   ///< Moved by ±Lx while free of contacts
    Deferred,  ///< Outside, but in contact: left for a later step
    Forced     ///< Outside by more than k_wrap_slack while in contact: moved anyway
};

/// Brings the body's x back into [0, Lx) according to the rules above.
Wrap wrap_x(b2BodyId body, double Lx);

/// Net number of +Lx jumps that wrap_x applied to a grain, from its x before and after the call.
/// Taken from the move itself, not from the side it left by: a grain a hair left of 0 (closer than
/// the resolution of x at Lx) is reduced to Lx, which rounds to 0, so it does not move and no jump
/// may be counted.
[[nodiscard]] long jump_count(double x_before, double x_after, double Lx);

/// x reduced to [0, Lx).
[[nodiscard]] double reduce_x(double x, double Lx);

}  // namespace hg
