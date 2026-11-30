// Trap-visit recorder (trap_visits.hpp): entry and exit of the visit disc, the state recorded on entry,
// periodic wrapping and the capture rule.
#include <cmath>
#include <limits>
#include <string>

#include "check.hpp"
#include "trap_visits.hpp"

namespace {

void test_visits() {
    // Two sites 10 apart in a box of 20, periodic in x.
    hg::TrapVisitRecorder r({{2.0, 5.0}, {12.0, 5.0}}, 20.0, true, 1.5);
    // A grain falls straight down through x = 2.5: enters the disc of site 0 at y <= 6.5 - ..., leaves below.
    for (int k = 0; k <= 40; ++k) {
        const double y = 9.0 - 0.2 * k;
        r.observe(0, 0.1 * k, 2.5, y, 0.0, -2.0);
    }
    r.finish(0, 4.1, 2.5, 1.0, false);
    CHECK(r.visits().size() == 1u);
    const auto& v = r.visits()[0];
    CHECK(v.site == 0 && !v.captured && std::isfinite(v.t_out) && v.t_out > v.t_in);
    CHECK(std::hypot(v.dx, v.dy) <= 1.5 && std::hypot(v.dx, v.dy) > 1.3);   // first step inside the disc
    CHECK(v.vy == -2.0 && v.vx == 0.0);
    CHECK(std::abs(v.dx - 0.5) < 1e-12);

    // The disc is crossed over the periodic edge: a site at x = 0.5 is seen from x = 19.5.
    hg::TrapVisitRecorder p({{0.5, 5.0}}, 20.0, true, 1.5);
    p.observe(3, 0.0, 19.5, 5.2, 0.1, 0.0);
    CHECK(p.visits().size() == 1u && std::abs(p.visits()[0].dx - (-1.0)) < 1e-12);
    p.observe(3, 0.1, 19.6, 5.2, 0.1, 0.0);
    CHECK(p.visits().size() == 1u);   // still the same visit
    p.observe(3, 0.2, 10.0, 5.2, 0.1, 0.0);
    CHECK(std::abs(p.visits()[0].t_out - 0.2) < 1e-12);
    p.observe(3, 0.3, 0.2, 5.2, 0.1, 0.0);
    CHECK(p.visits().size() == 2u);   // a second visit to the same site

    // Capture: a trapped grain at rest within the tolerance of the site; another one next to it is not.
    hg::TrapVisitRecorder c({{2.0, 5.0}}, 20.0, true, 1.5);
    c.observe(1, 0.0, 2.1, 5.3, 0.0, 0.0);
    c.observe(2, 0.0, 2.1, 5.3, 0.0, 0.0);
    c.finish(1, 9.0, 2.0, 5.01, true);
    c.finish(2, 9.0, 2.0, 5.5, true);
    CHECK(c.visits()[0].captured && std::isnan(c.visits()[0].t_out));
    CHECK(!c.visits()[1].captured && c.visits()[1].t_out == 9.0);
    // Two grains with interleaved ids keep separate visits.
    CHECK(c.visits().size() == 2u);
}

}  // namespace

int main() {
    test_visits();
    if (g_failures) std::cerr << g_failures << " check(s) failed\n";
    return g_failures ? 1 : 0;
}
