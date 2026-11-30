#include "periodic.hpp"

#include <cmath>

#include "box2d_util.hpp"

namespace hg {

double reduce_x(double x, double Lx) {
    x -= Lx * std::floor(x / Lx);
    return x < Lx ? x : 0.0;
}

long jump_count(double x_before, double x_after, double Lx) { return std::lround((x_after - x_before) / Lx); }

namespace {
bool touching(b2BodyId body) {
    b2ContactData cd[4];
    const int n = b2Body_GetContactData(body, cd, 4);
    for (int k = 0; k < n; ++k)
        if (cd[k].manifold.pointCount > 0) return true;
    return false;
}
}  // namespace

Wrap wrap_x(b2BodyId body, double Lx) {
    const auto p = b2Body_GetPosition(body);
    const double x = p.x;
    if (x >= 0.0 && x < Lx) return Wrap::None;
    const double overshoot = x < 0.0 ? -x : x - Lx;
    const bool forced = overshoot > k_wrap_slack;
    if (!forced && touching(body)) return Wrap::Deferred;
    // Rounding to the position type can land exactly on Lx.
    auto xr = static_cast<pos_t>(reduce_x(x, Lx));
    if (xr >= static_cast<pos_t>(Lx)) xr = 0;
    b2Body_SetTransform(body, b2Pos{xr, p.y}, b2Body_GetRotation(body));
    return forced ? Wrap::Forced : Wrap::Wrapped;
}

}  // namespace hg
