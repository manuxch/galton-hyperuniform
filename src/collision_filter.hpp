/// \file collision_filter.hpp
/// \brief Collision categories. In dilute mode grains do not interact with each other, only with
/// obstacles and walls: this is what lets one world hold ~10^3 independent trajectories.
/// In dense mode they do.

#pragma once

#include <cstdint>

#include <box2d/box2d.h>

#include "params.hpp"

namespace hg {

enum Category : std::uint64_t {
    k_cat_grain = 0x1,
    k_cat_obstacle = 0x2,
    k_cat_wall = 0x4,
    k_cat_image = 0x8,  ///< Periodic image of a grain near an x edge (dense mode): touches grains only
};

[[nodiscard]] b2Filter grain_filter(Mode mode);
[[nodiscard]] b2Filter obstacle_filter();
[[nodiscard]] b2Filter wall_filter();
[[nodiscard]] b2Filter image_filter();

}  // namespace hg
