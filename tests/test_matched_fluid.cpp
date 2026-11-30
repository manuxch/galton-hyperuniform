// Matched fluid (matched_fluid.hpp): the hard core is never violated, a hard-disk fluid at low
// density has g = 1 outside the core, the potential table survives a text round trip, and IBI
// recovers a known potential from the g(r) it produces.
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "array_structure.hpp"
#include "check.hpp"
#include "matched_fluid.hpp"

namespace {

hg::PairPotential flat(double core, double dr, int bins, double u = 0.0) {
    hg::PairPotential p;
    p.r_core = core, p.dr = dr;
    p.u.assign(static_cast<std::size_t>(bins), u);
    return p;
}

std::vector<double> sample_g(hg::FluidMC& mc, double r_cut, double dr, int samples) {
    std::vector<double> g;
    for (int s = 0; s < samples; ++s) {
        mc.sweep(5);
        const auto gr = hg::pair_correlation(mc.points(), mc.box(), r_cut, dr);
        if (g.empty()) g.assign(gr.size(), 0.0);
        for (std::size_t k = 0; k < gr.size(); ++k) g[k] += gr[k].g / samples;
    }
    return g;
}

void test_hard_disks() {
    const double L = 40, core = 0.5, dr = 0.1;
    hg::FluidMC mc(L, L, 400, flat(core, dr, 20), 3);  // phi = 400 pi 0.25^2 / 1600 = 0.05
    mc.sweep(100);
    const auto dmin = hg::min_center_distance(mc.points(), L, L, true);
    CHECK(dmin >= core);
    CHECK(mc.acceptance() > 0.3);  // dilute: the step reaches its cap and most moves are accepted
    const auto g = sample_g(mc, 2.0, dr, 200);
    for (std::size_t k = 0; k < g.size(); ++k) {
        const double r0 = dr * static_cast<double>(k);
        if (r0 + dr <= core) CHECK(g[k] == 0);
        // Low density: g close to 1 beyond the core (contact value ~1 + 2 phi for hard disks).
        if (r0 >= core + 0.1) CHECK(std::abs(g[k] - 1) < 0.15);
    }
}

void test_round_trip() {
    auto p = flat(0.4, 0.1117, 7);
    for (std::size_t k = 0; k < p.u.size(); ++k) p.u[k] = std::sin(static_cast<double>(k)) / 3;
    const auto q = hg::potential_from_text(hg::potential_to_text(p, "# x: 1\n"), "round trip");
    CHECK(q.r_core == p.r_core && q.dr == p.dr && q.u == p.u);
    // Linear between bin centres, zero from r_cut (7 dr = 0.782) on, and continuous up to it.
    CHECK(std::abs(p.at(4.5 * p.dr) - p.u[4]) < 1e-12);
    CHECK(std::abs(p.at(5.0 * p.dr) - 0.5 * (p.u[4] + p.u[5])) < 1e-12);
    CHECK(p.at(0.79) == 0.0 && std::abs(p.at(p.r_cut() - 1e-9)) < 1e-6);
    // Bins inside the core take the value of the first bin above it (bin 3 holds r_core = 0.4).
    CHECK(std::abs(p.at(0.30) - p.u[3]) < 1e-12 && std::abs(p.at(0.05) - p.u[3]) < 1e-12);
    expect_error("bins", "header declares", [] { (void)hg::potential_from_text("# r_core: 1\n# dr: 1\n# bins: 2\n0 1\n", "t"); });
}

void test_ibi_recovers_potential() {
    // A soft shoulder: u = 1.5 kT for r < 1.2, core 0.5, at density 0.25.
    const double L = 40, core = 0.5, dr = 0.1, r_cut = 2.0;
    const int n = 400, bins = 20;
    auto truth = flat(core, dr, bins);
    for (int k = 0; k < bins; ++k)
        if ((k + 1) * dr <= 1.2 + 1e-9) truth.u[static_cast<std::size_t>(k)] = 1.5;
    hg::FluidMC mc(L, L, n, truth, 11);
    mc.sweep(200);
    const auto g_true = sample_g(mc, r_cut, dr, 400);
    hg::IbiOptions opt;
    opt.iterations = 25;
    opt.equilibration_sweeps = 50;
    opt.samples = 100;
    const auto fit = hg::fit_potential(L, L, n, core, dr, g_true, opt, 5);
    CHECK(fit.history.back().rms < 0.05);
    CHECK(fit.history.back().rms < 0.5 * fit.history.front().rms);
    // The potential is recovered where pairs are well sampled.
    for (int k = 6; k < bins; ++k) CHECK(std::abs(fit.pot.u[static_cast<std::size_t>(k)] - truth.u[static_cast<std::size_t>(k)]) < 0.3);
}

}  // namespace

int main() {
    test_hard_disks();
    test_round_trip();
    test_ibi_recovers_potential();
    return report("matched_fluid");
}
