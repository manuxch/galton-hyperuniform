/// \file box2d_util.hpp
/// \brief Small helpers that keep positions in double precision when Box2D is built with
/// BOX2D_DOUBLE_PRECISION (b2Pos is then a pair of doubles; otherwise it is b2Vec2).

#pragma once

#include <box2d/box2d.h>

namespace hg {

using pos_t = decltype(b2Pos{}.x);

/// World position from double coordinates, without an intermediate float.
[[nodiscard]] inline b2Pos make_pos(double x, double y) { return b2Pos{static_cast<pos_t>(x), static_cast<pos_t>(y)}; }

/// True if this build uses double-precision positions.
inline constexpr bool k_double_positions = sizeof(pos_t) == sizeof(double);

}  // namespace hg
