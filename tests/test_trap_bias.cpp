// Trap-pair penalty (trap_bias.hpp): the traps kept move by move equal the traps recomputed from
// scratch, the energy kept equals the energy of those traps, a zero penalty leaves the Monte Carlo
// bit for bit as without bias, and a strong penalty removes the close pairs of traps.
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

#include "check.hpp"
#include "matched_fluid.hpp"
#include "trap_bias.hpp"

namespace {

constexpr double L = 40.0, R = 0.2, DG = 1.2;
constexpr int N = 320;  // rho_O = 0.2

hg::PairPotential flat() {
    hg::PairPotential p;
    p.r_core = 2 * R, p.dr = 0.1;
    p.u.assign(30, 0.0);
    return p;
}

std::set<std::pair<std::size_t, std::size_t>> keys(const std::vector<hg::VTrap>& t) {
    std::set<std::pair<std::size_t, std::size_t>> s;
    for (const auto& v : t) s.insert({std::min(v.i, v.j), std::max(v.i, v.j)});
    return s;
}

int close_pairs(const std::vector<hg::VTrap>& t, double r) {
    int n = 0;
    for (std::size_t a = 0; a < t.size(); ++a)
        for (std::size_t b = a + 1; b < t.size(); ++b) {
            double dx = t[a].grain.x - t[b].grain.x, dy = t[a].grain.y - t[b].grain.y;
            dx -= L * std::round(dx / L), dy -= L * std::round(dy / L);
            if (std::hypot(dx, dy) < r) ++n;
        }
    return n;
}

void test_bookkeeping() {
    hg::FluidMC mc(L, L, N, flat(), 7);
    mc.sweep(20);
    hg::TrapPairBias bias(mc.points(), L, L, R, DG, {{1.5, 1.0}, {2.5, 0.5}}, 0.7, 0.8, 0.6, 0.4);
    CHECK(!bias.traps().empty());
    mc.sweep(30, &bias);
    const auto fresh = bias.traps_from_scratch(mc.points());
    CHECK(keys(bias.traps()) == keys(fresh));
    // Same sites: match each kept trap to the fresh one of the same pair.
    double worst = 0.0;
    for (const auto& t : bias.traps())
        for (const auto& f : fresh)
            if (std::min(t.i, t.j) == std::min(f.i, f.j) && std::max(t.i, t.j) == std::max(f.i, f.j)) {
                double dx = t.grain.x - f.grain.x, dy = t.grain.y - f.grain.y;
                dx -= L * std::round(dx / L), dy -= L * std::round(dy / L);
                worst = std::max(worst, std::hypot(dx, dy));
            }
    CHECK(worst < 1e-9);
    CHECK(std::abs(bias.energy() - bias.energy_of_traps()) < 1e-6 * std::max(1.0, std::abs(bias.energy())));
    // Passages closed: the counts kept move by move equal the recount, trap by trap.
    bool same = bias.blocks().size() == bias.traps().size();
    for (std::size_t k = 0; same && k < bias.traps().size(); ++k) same = bias.blocks()[k] == bias.block_count(bias.traps()[k], mc.points());
    CHECK(same);
    // Triplets: the same, trap by trap.
    bool same_t = bias.triplets().size() == bias.traps().size();
    for (std::size_t k = 0; same_t && k < bias.traps().size(); ++k)
        same_t = bias.triplets()[k] == bias.triplet_count(bias.traps()[k], mc.points());
    CHECK(same_t);
    CHECK(bias.total_triplet() > 0);
    // Narrow pairs: the count kept equals the recount.
    CHECK(bias.total_narrow() == bias.narrow_count(mc.points()));
    CHECK(bias.total_narrow() > 0);
}

// The recounts (no point moved) must not see a phantom obstacle at the origin: several seeds, so that some trap sits near
// the corner of the torus (seeds 4 and 12 failed before the fix).
void test_recount_near_origin() {
    for (const std::uint64_t seed : {4u, 12u, 6u, 9u}) {
        hg::FluidMC mc(L, L, N, flat(), seed);
        mc.sweep(20);
        hg::TrapPairBias bias(mc.points(), L, L, R, DG, {{1.5, 1.0}, {2.5, 0.5}}, 0.7, 0.8, 0.6, 0.4);
        mc.sweep(30, &bias);
        bool same = true;
        for (std::size_t k = 0; same && k < bias.traps().size(); ++k)
            same = bias.blocks()[k] == bias.block_count(bias.traps()[k], mc.points()) &&
                   bias.triplets()[k] == bias.triplet_count(bias.traps()[k], mc.points());
        CHECK(same);
    }
}

void test_narrow_term_moves_the_count() {
    hg::FluidMC lo(L, L, N, flat(), 17), hi(L, L, N, flat(), 17);
    lo.sweep(10);
    hi.sweep(10);
    hg::TrapPairBias down(lo.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, 0.0, 0.0, 2.0), up(hi.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, 0.0, 0.0, -1.0);
    lo.sweep(40, &down);
    hi.sweep(40, &up);
    CHECK(down.total_narrow() < up.total_narrow());
    CHECK(down.total_narrow() == down.narrow_count(lo.points()));
}

void test_triplet_term_moves_the_count() {
    hg::FluidMC lo(L, L, N, flat(), 13), hi(L, L, N, flat(), 13);
    lo.sweep(10);
    hi.sweep(10);
    hg::TrapPairBias down(lo.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, 0.0, 3.0), up(hi.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, 0.0, -1.0);
    lo.sweep(40, &down);
    hi.sweep(40, &up);
    const auto per = [](const hg::TrapPairBias& b) { return static_cast<double>(b.total_triplet()) / static_cast<double>(b.traps().size()); };
    CHECK(per(down) < per(up));
}

void test_block_term_moves_the_count() {
    hg::FluidMC lo(L, L, N, flat(), 9), hi(L, L, N, flat(), 9);
    lo.sweep(10);
    hi.sweep(10);
    hg::TrapPairBias down(lo.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, 3.0), up(hi.points(), L, L, R, DG, {{1.0, 0.0}}, 0.0, -1.0);
    lo.sweep(40, &down);
    hi.sweep(40, &up);
    const auto per = [](const hg::TrapPairBias& b) { return static_cast<double>(b.total_block()) / static_cast<double>(b.traps().size()); };
    CHECK(per(down) < per(up));
}

void test_zero_penalty_is_neutral() {
    hg::FluidMC a(L, L, N, flat(), 11), b(L, L, N, flat(), 11);
    hg::TrapPairBias zero(b.points(), L, L, R, DG, {{2.0, 0.0}});
    a.sweep(10);
    b.sweep(10, &zero);
    bool same = true;
    for (std::size_t k = 0; k < a.points().size(); ++k)
        same = same && a.points()[k].x == b.points()[k].x && a.points()[k].y == b.points()[k].y;
    CHECK(same);
}

void test_strong_penalty_separates() {
    hg::FluidMC free_mc(L, L, N, flat(), 5), held(L, L, N, flat(), 5);
    free_mc.sweep(60);
    held.sweep(10);
    hg::TrapPairBias bias(held.points(), L, L, R, DG, {{1.5, 20.0}});
    held.sweep(50, &bias);
    const int n_free = close_pairs(hg::TrapPairBias(free_mc.points(), L, L, R, DG, {{1.5, 0.0}}).traps(), 1.5 * DG);
    const int n_held = close_pairs(bias.traps(), 1.5 * DG);
    CHECK(n_free > 0);
    CHECK(n_held == 0);
}

void test_start_points() {
    hg::FluidMC a(L, L, N, flat(), 3);
    hg::FluidMC b(L, L, a.points(), flat(), 3);
    CHECK(b.points().size() == a.points().size());
    std::vector<hg::Point> bad = {{1.0, 1.0}, {1.1, 1.0}};
    bool threw = false;
    try {
        hg::FluidMC c(L, L, bad, flat(), 3);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

}  // namespace

int main() {
    test_bookkeeping();
    test_zero_penalty_is_neutral();
    test_strong_penalty_separates();
    test_start_points();
    test_block_term_moves_the_count();
    test_triplet_term_moves_the_count();
    test_narrow_term_moves_the_count();
    test_recount_near_origin();
    return report("trap_bias");
}
