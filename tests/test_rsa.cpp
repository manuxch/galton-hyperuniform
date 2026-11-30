// RSA generator (rsa.hpp): the strict reader accepts the file, the exclusion distance holds on the
// torus, the count and density are exact, the same seed gives the same file, and impossible
// specifications are rejected.
#include <cmath>
#include <stdexcept>
#include <string>

#include "check.hpp"
#include "obstacles_io.hpp"
#include "rsa.hpp"

namespace {

hg::RsaSpec spec() {
    hg::RsaSpec s;
    s.Lx = 88.904022, s.Ly = 74.912246, s.n = 1332, s.radius = 0.2, s.seed = 7;
    s.created = "2026-11-09";
    s.generator_version = "test";
    return s;
}

void test_pattern() {
    const std::string file = hg::random_sequential(spec());
    const auto o = hg::parse_obstacles(file, "rsa");
    CHECK(o.points.size() == 1332u);
    CHECK(o.cls == "rsa");
    CHECK(o.boundary == hg::Boundary::PeriodicX);
    CHECK(std::abs(o.rho_O - 0.2) < 1e-6);
    // the exclusion distance holds with the minimum image in x and in y
    double dmin = 1e9;
    for (std::size_t i = 0; i < o.points.size(); ++i)
        for (std::size_t j = i + 1; j < o.points.size(); ++j) {
            double dx = std::abs(o.points[i].x - o.points[j].x), dy = std::abs(o.points[i].y - o.points[j].y);
            dx = std::min(dx, o.Lx - dx);
            dy = std::min(dy, o.Ly - dy);
            dmin = std::min(dmin, std::hypot(dx, dy));
        }
    CHECK(dmin >= 0.4 * (1 - 1e-9));
    CHECK(dmin < 0.5);  // far below jamming the closest pair sits near the core
    CHECK(file == hg::random_sequential(spec()));
    auto t = spec();
    t.seed = 8;
    CHECK(file != hg::random_sequential(t));
    t.exclusion = 1.0;
    const auto w = hg::parse_obstacles(hg::random_sequential(t), "rsa D = 1");
    CHECK(w.d_min >= 1.0 * (1 - 1e-9));
}

void test_rejects() {
    const auto throws = [](hg::RsaSpec s) {
        try {
            (void)hg::random_sequential(s);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    auto s = spec();
    s.exclusion = 0.3;  // below the hard core 2R
    CHECK(throws(s));
    s = spec();
    s.exclusion = 2.5;  // covered fraction 0.98
    CHECK(throws(s));
    s = spec();
    s.n = 1;
    CHECK(throws(s));
}

}  // namespace

int main() {
    test_pattern();
    test_rejects();
    return report("rsa");
}
