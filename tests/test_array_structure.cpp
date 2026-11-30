// Structural statistics (array_structure.hpp) against cases with known answers: a triangular
// lattice (neighbours, pairs, V traps, voids, accessible area, Bragg peaks, g(r)), a few hand-made
// pairs (where a grain rests, and when it does not), and a Poisson pattern (S = 1, variance = mean,
// g = 1).
#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include "array_structure.hpp"
#include "check.hpp"
#include "lattice.hpp"
#include "obstacles_io.hpp"
#include "random.hpp"

namespace {

hg::Obstacles lattice(double a, double R, int nx, int ny) {
    hg::LatticeSpec s;
    s.spacing = a, s.radius = R, s.columns = nx, s.rows = ny;
    s.created = "2026-11-04";
    s.generator_version = "test";
    return hg::parse_obstacles(hg::triangular_lattice(s), "lattice");
}

void test_lattice() {
    const double a = 3.0, R = 0.5;
    const int nx = 20, ny = 20;
    const auto o = lattice(a, R, nx, ny);
    const hg::Box box = hg::dynamic_box(o);
    const auto n = static_cast<double>(o.points.size());

    const auto nn = hg::nearest_distances(o.points, box);
    CHECK(std::all_of(nn.begin(), nn.end(), [&](double d) { return std::abs(d - a) < 1e-6; }));

    // Six neighbours at a, open in y: nx horizontal pairs per row, 2 nx diagonal ones per pair of rows.
    CHECK(hg::close_pairs(o.points, box, 1.1 * a).size() == static_cast<std::size_t>(nx * ny + 2 * nx * (ny - 1)));

    // Free gap a - 2R = 2. A grain of 1.9 passes everywhere.
    CHECK(hg::v_traps(o.points, box, R, 1.9).empty());
    // Of 2.2 (contact distance 1.6): it rests on every pair, horizontal (0.557 above the pair, clear of
    // the obstacle a sqrt(3)/2 above) and diagonal (its rest point lies between the two obstacles
    // when the height sqrt(1.6^2 - 1.5^2) is below a / (2 sqrt 3)).
    CHECK(hg::v_traps(o.points, box, R, 2.2).size() == static_cast<std::size_t>(nx * ny + 2 * nx * (ny - 1)));
    // Of 2.5 (contact distance 1.75, height 0.901): the diagonal rest points fall outside the pair, and
    // the obstacle above blocks the horizontal ones except on the top row.
    const auto top = hg::v_traps(o.points, box, R, 2.5);
    CHECK(top.size() == static_cast<std::size_t>(nx));
    const double y_top = (ny - 1) * a * std::sqrt(3.0) / 2;
    CHECK(std::all_of(top.begin(), top.end(), [&](const hg::VTrap& t) {
        return std::abs(t.grain.y - (y_top + std::sqrt(1.75 * 1.75 - 1.5 * 1.5))) < 1e-6 && t.grain.x >= 0 && t.grain.x < o.Lx;
    }));

    // Voids: the largest is the circumradius a / sqrt(3); a grain centre fits where the distance to
    // every obstacle exceeds R + dg/2, a fraction 1 - rho pi (R + dg/2)^2 while the disks do not overlap.
    const auto vd = hg::void_distances(o.points, box, 200000, 7, a);
    CHECK(vd.back() <= a / std::sqrt(3.0) + 1e-9 && vd.back() > 0.97 * a / std::sqrt(3.0));
    const double reach = R + 0.5;
    const double accessible =
        static_cast<double>(vd.end() - std::lower_bound(vd.begin(), vd.end(), reach)) / static_cast<double>(vd.size());
    CHECK(std::abs(accessible - (1 - o.rho_O * std::numbers::pi * reach * reach)) < 0.01);

    // S(k) on the torus (an even number of rows makes the lattice periodic in y too): zero below
    // the first Bragg peak, N on it (|k| = 4 pi / (a sqrt 3)).
    hg::Box torus = box;
    torus.periodic_y = true;
    const double k_bragg = 4 * std::numbers::pi / (a * std::sqrt(3.0));
    const auto modes = hg::structure_factor(o.points, torus, 1.05 * k_bragg);
    double below = 0, peak = 0;
    for (const auto& m : modes) {
        const double k = std::hypot(m.kx, m.ky);
        if (k < 0.95 * k_bragg) below = std::max(below, m.S);
        else if (std::abs(k - k_bragg) < 1e-6) peak = std::max(peak, m.S);
    }
    CHECK(below < 1e-6);
    CHECK(std::abs(peak - n) < 1e-3 * n);

    // g(r): nothing below a, and the first shell (six neighbours) in the bin holding a.
    const double dr = a / 50;
    const auto gr = hg::pair_correlation(o.points, torus, 2.5 * a, dr);
    long before = 0, shell = 0;
    for (const auto& b : gr)  // a falls on a bin edge: count both bins touching it
        if (b.r + 0.5 * dr < a - 1e-6) before += b.pairs;
        else if (b.r - 0.5 * dr <= a + 1e-6) shell += b.pairs;
    CHECK(before == 0);
    CHECK(shell == 6 * static_cast<long>(o.points.size()));
}

void test_pairs() {
    const hg::Box b{40, 40, true, false};
    // Two obstacles 2 apart, R = 0.5: free gap 1.
    std::vector<hg::Point> p{{10, 10}, {12, 10}};
    CHECK(hg::v_traps(p, b, 0.5, 0.9).empty());  // passes
    auto t = hg::v_traps(p, b, 0.5, 1.5);         // rests at height sqrt(1.25^2 - 1) above the pair
    CHECK(t.size() == 1 && std::abs(t[0].grain.x - 11) < 1e-12 && std::abs(t[0].grain.y - 10.75) < 1e-12);
    // A third obstacle where the grain would sit blocks the trap.
    p.push_back({11, 11.5});
    CHECK(hg::v_traps(p, b, 0.5, 1.5).empty());
    // One obstacle straight above the other: no rest point between them.
    CHECK(hg::v_traps({{10, 10}, {10, 11.8}}, b, 0.5, 1.5).empty());
    // Steep pair: the rest point falls outside it in x, the grain rolls off.
    CHECK(hg::v_traps({{10, 10}, {10.3, 11.8}}, b, 0.5, 1.5).empty());
    // Across the periodic edge: same trap, grain x reduced into [0, Lx).
    t = hg::v_traps({{39.5, 10}, {1.5, 10}}, b, 0.5, 1.5);
    CHECK(t.size() == 1 && std::abs(t[0].grain.x - 0.5) < 1e-12);
    t = hg::v_traps({{38.5, 10}, {0.5, 10}}, b, 0.5, 1.5);
    CHECK(t.size() == 1 && std::abs(t[0].grain.x - 39.5) < 1e-12);
    // Pairs and nearest distances use the minimum image in x only.
    CHECK(hg::close_pairs({{0.5, 1}, {39.5, 1}, {0.5, 39.5}}, b, 2).size() == 1);
    const auto nn = hg::nearest_distances({{0.5, 1}, {39.5, 1}, {0.5, 39.5}}, b);
    CHECK(std::abs(nn[0] - 1) < 1e-12 && std::abs(nn[1] - 1) < 1e-12 && std::abs(nn[2] - 38.5) < 1e-9);
}

void test_poisson() {
    // One realization: at window radii comparable to the box the variance rests on a few small-k
    // modes and fluctuates from pattern to pattern, so the radii stay small against the box.
    const hg::Box b{200, 200, true, true};
    hg::Rng rng(3);
    std::vector<hg::Point> p(20000);
    for (auto& q : p) q = {rng.uniform(0, 200), rng.uniform(0, 200)};
    const auto modes = hg::structure_factor(p, b, 1.0);
    double s = 0;
    for (const auto& m : modes) s += m.S;
    CHECK(std::abs(s / static_cast<double>(modes.size()) - 1) < 0.05);
    for (const auto& w : hg::number_variance(p, b, {1.5, 3}, 4000, 5))
        CHECK(std::abs(w.variance / w.mean - 1) < 0.1);
    const auto gr = hg::pair_correlation(p, b, 5, 0.5);
    for (const auto& g : gr)
        if (g.r > 1) CHECK(std::abs(g.g - 1) < 0.1);
    // Open in y: windows and references keep away from the walls, same answer.
    const hg::Box open{200, 200, true, false};
    for (const auto& w : hg::number_variance(p, open, {3}, 4000, 5)) CHECK(std::abs(w.variance / w.mean - 1) < 0.1);
    // Void distribution of a Poisson pattern: P(r_v > r) = exp(-rho pi r^2).
    const auto vd = hg::void_distances(p, open, 20000, 9, 5);
    const double r_med = vd[vd.size() / 2];
    CHECK(std::abs(std::exp(-0.5 * std::numbers::pi * r_med * r_med) - 0.5) < 0.02);
}

}  // namespace

int main() {
    test_lattice();
    test_pairs();
    test_poisson();
    return report("array_structure");
}
