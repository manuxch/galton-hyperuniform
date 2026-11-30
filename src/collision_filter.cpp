#include "collision_filter.hpp"

namespace hg {

namespace {
b2Filter make(std::uint64_t category, std::uint64_t mask) {
    b2Filter f = b2DefaultFilter();
    f.categoryBits = category;
    f.maskBits = mask;
    f.groupIndex = 0;
    return f;
}
}  // namespace

b2Filter grain_filter(Mode mode) {
    const std::uint64_t mask = k_cat_obstacle | k_cat_wall |
                               (mode == Mode::Dense ? std::uint64_t{k_cat_grain | k_cat_image} : std::uint64_t{0});
    return make(k_cat_grain, mask);
}

b2Filter obstacle_filter() { return make(k_cat_obstacle, k_cat_grain); }

b2Filter wall_filter() { return make(k_cat_wall, k_cat_grain); }

b2Filter image_filter() { return make(k_cat_image, k_cat_grain); }

}  // namespace hg
