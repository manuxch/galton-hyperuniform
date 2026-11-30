// Dense mode: parameter rules, a single grain in the dense world is the dilute run bit for bit, the
// constant-flux feed keeps its rate, grains do not overlap, and a collision across the periodic seam is the same
// collision as in the middle of the box (periodic images of the grains).
#include <algorithm>
#include <cmath>
#include <format>
#include <string>
#include <vector>

#include "board_builder.hpp"
#include "check.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "simulation.hpp"

namespace {

hg::Params dense_params(const hg::Params& base, int n_grains, int n_live, double rate) {
    hg::Params p = base;
    p.mode = hg::Mode::Dense;
    p.grain = hg::ContactPair{0.5, 0.3};
    p.feed_rate = rate;
    p.n_grains = n_grains;
    p.n_live = n_live;
    return p;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_dense <params.in> <example_obstacles.obs>\n";
        return 2;
    }
    const hg::Params base = hg::read_params(argv[1]);
    const hg::Obstacles obs = hg::read_obstacles(argv[2]);

    // Parameter rules.
    {
        hg::Params p = dense_params(base, 10, 5, 0.01);
        CHECK(hg::dump_params(p).find("feed_rate: 0.01") != std::string::npos);
        CHECK(hg::dump_params(base).find("feed_rate") == std::string::npos);
    }

    // One grain in the dense world is the dilute grain: same trajectory, bit for bit.
    {
        hg::Params d = base;
        d.n_grains = 1;
        d.max_time = 60.0;
        d.injection_x = 5.0;
        d.injection_spread = 0.0;
        hg::DiluteRun dil(d, obs);
        dil.run();
        hg::Params n = dense_params(d, 1, 4, 0.001);
        hg::DiluteRun den(n, obs);
        den.run();
        const auto& a = dil.trajectories();
        const auto& b = den.trajectories();
        CHECK(a.size() == 1 && b.size() == 1);
        CHECK(a[0].dx == b[0].dx && a[0].x_exit == b[0].x_exit && a[0].hits == b[0].hits && a[0].v_min == b[0].v_min);
        CHECK(a[0].trapped == b[0].trapped && (std::isnan(a[0].t_exit) ? std::isnan(b[0].t_exit) : a[0].t_exit == b[0].t_exit));
        CHECK(den.summary().fed == 1);
    }

    // The feed keeps its rate: the k-th grain enters at t = (k - 1) / (rate Lx).
    {
        const double rate = 0.05;
        hg::Params p = dense_params(base, 60, 60, rate);
        p.max_time = 400.0;
        hg::DiluteRun run(p, obs);
        const double Lx = run.board().geometry().Lx;
        long step_at_30 = -1;
        while (run.step())
            if (step_at_30 < 0 && run.summary().fed >= 30) step_at_30 = run.steps();
        const double t30 = static_cast<double>(step_at_30) * p.solver.time_step;
        const double expected = 29.0 / (rate * Lx);
        std::cout << std::format("feed: 30th grain at t = {:.2f}, expected {:.2f}; fed {}, rejected {}, blocked {}\n", t30, expected,
                                 run.summary().fed, run.summary().feed_rejected, run.summary().feed_blocked);
        CHECK(std::abs(t30 - expected) < 0.05 * expected + 0.01);
        CHECK(run.summary().fed == 60);
        CHECK(run.trajectories().size() == 60);
    }

    // Grains do not overlap (periodic minimum image), also across the seam.
    {
        hg::Params p = dense_params(base, 80, 80, 0.4);
        p.max_time = 300.0;
        hg::DiluteRun run(p, obs);
        const double Lx = run.board().geometry().Lx;
        double worst = 0.0;
        long checked = 0;
        for (long s = 0; run.step(); ++s) {
            if (s % 50 != 0) continue;
            std::vector<std::array<double, 2>> pts;
            for (std::size_t i = 0; i < 80; ++i) {
                double x, y, vx, vy;
                if (run.grain_state(i, x, y, vx, vy)) pts.push_back({x, y});
            }
            for (std::size_t i = 0; i < pts.size(); ++i)
                for (std::size_t j = i + 1; j < pts.size(); ++j) {
                    double dx = std::abs(pts[i][0] - pts[j][0]);
                    dx = std::min(dx, Lx - std::fmod(dx, Lx));
                    const double d = std::hypot(dx, pts[i][1] - pts[j][1]);
                    worst = std::max(worst, 1.0 - d);   // penetration of two unit discs
                    ++checked;
                }
        }
        std::cout << std::format("overlap: deepest penetration {:.4f} d over {} pairs\n", worst, checked);
        CHECK(checked > 1000);
        CHECK(worst < 0.05);
    }

    // A head-on collision across the seam equals the one in the middle of the box.
    {
        const auto collide = [&](double xl, double xr) {
            hg::Params p = dense_params(base, 2, 2, 0.001);
            p.max_time = 5.0;
            hg::DiluteRun run(p, obs);
            const double y = run.board().geometry().top - 1.5;   // in the free entry zone
            const long a = run.inject_grain(xl, y, 1.0, 0.0);
            const long b = run.inject_grain(xr, y, -1.0, 0.0);
            for (int k = 0; k < 400; ++k) run.step();   // t = 0.4: the grains meet at t = 0.1
            double x, yy, vxa, vya, vxb, vyb;
            CHECK(run.grain_state(static_cast<std::size_t>(a), x, yy, vxa, vya));
            CHECK(run.grain_state(static_cast<std::size_t>(b), x, yy, vxb, vyb));
            return std::array<double, 4>{vxa, vxb, vya, vyb};
        };
        const double Lx = hg::DiluteRun(dense_params(base, 2, 2, 0.001), obs).board().geometry().Lx;
        const auto mid = collide(0.5 * Lx - 0.6, 0.5 * Lx + 0.6);
        const auto seam = collide(Lx - 0.6, 0.6);   // the second grain is 1.2 d ahead of the first across the seam
        std::cout << std::format("collision in the middle: vx = {:.4f} {:.4f}; across the seam: vx = {:.4f} {:.4f}\n", mid[0], mid[1],
                                 seam[0], seam[1]);
        CHECK(std::abs(mid[0] + mid[1]) < 1e-3);        // momentum
        CHECK(mid[0] < -0.3 && mid[1] > 0.3);           // they rebound
        CHECK(std::abs(seam[0] - mid[0]) < 2e-3 && std::abs(seam[1] - mid[1]) < 2e-3);
        CHECK(std::abs(seam[0] + seam[1]) < 1e-3);
    }

    // One source per species (two-source mixing): every grain starts within injection_spread of the source of its species, in dense
    // and in dilute mode.
    for (const bool dense : {true, false}) {
        hg::Params p = dense ? dense_params(base, 60, 60, 0.05) : base;
        if (!dense) p.n_grains = 60;
        p.max_time = 50.0;
        p.species_diameter = {1.0, 1.0};
        p.species_mass = {1.0, 1.0};
        p.species_fraction = {1.0, 1.0};
        p.injection_spread = 0.5;
        hg::Params probe = p;
        const double Lx = hg::DiluteRun(probe, obs).board().geometry().Lx;
        p.species_injection_x = {0.25 * Lx, 0.75 * Lx};
        hg::DiluteRun run(p, obs);
        run.run();
        int n[2] = {0, 0};
        bool inside = true;
        for (const auto& t : run.trajectories()) {
            const double src = p.species_injection_x[static_cast<std::size_t>(t.species)];
            inside = inside && std::abs(t.x_inject - src) <= p.injection_spread + 1e-9;
            ++n[t.species];
        }
        std::cout << std::format("{} sources: {} and {} grains, all within the spread: {}\n", dense ? "dense" : "dilute", n[0], n[1], inside);
        CHECK(inside);
        CHECK(n[0] + n[1] == 60 && std::abs(n[0] - n[1]) <= 4);   // the equidistributed assignment of species.hpp
    }

    // Per-species contact coefficients: a head-on collision of two species gives e = mean of their grain-grain values.
    {
        const auto collide = [&](double e0, double e1) {
            hg::Params p = dense_params(base, 2, 2, 0.001);
            p.max_time = 5.0;
            p.species_diameter = {1.0, 1.0};
            p.species_mass = {1.0, 1.0};
            p.species_fraction = {1.0, 1.0};
            p.species_restitution = {0.5, 0.5};
            p.species_friction = {0.3, 0.3};
            p.species_restitution_grain = {e0, e1};
            p.species_friction_grain = {0.3, 0.3};
            hg::DiluteRun run(p, obs);
            const double Lx = run.board().geometry().Lx, y = run.board().geometry().top - 1.5;
            const long a = run.inject_grain(0.5 * Lx - 0.6, y, 1.0, 0.0);   // species 0
            const long b = run.inject_grain(0.5 * Lx + 0.6, y, -1.0, 0.0);  // species 1
            for (int k = 0; k < 400; ++k) run.step();
            double x, yy, vxa, vya, vxb, vyb;
            CHECK(run.grain_state(static_cast<std::size_t>(a), x, yy, vxa, vya));
            CHECK(run.grain_state(static_cast<std::size_t>(b), x, yy, vxb, vyb));
            return std::array<double, 2>{vxa, vxb};
        };
        for (const auto& c : {std::array<double, 2>{0.8, 0.8}, {0.2, 0.6}, {0.9, 0.3}}) {
            const auto v = collide(c[0], c[1]);
            const double e = 0.5 * (c[0] + c[1]);
            std::cout << std::format("species e_grain {} and {}: vx after = {:.4f} {:.4f}, expected -/+ {:.4f}\n", c[0], c[1], v[0], v[1], e);
            CHECK(std::abs(v[0] + e) < 3e-3 && std::abs(v[1] - e) < 3e-3);
        }
    }
    // Stop rules: trapped grains stay; the run ends max_time after the last injection ("horizon"), or once no grain
    // is due and every grain inside has been slower than rest_speed for rest_window ("rest"). The grains inside then
    // are trapped, with their injection time and final state.
    {
        hg::Params p = dense_params(base, 5, 5, 0.05);
        p.max_time = 3.0;   // far too short for any grain to cross the band
        hg::DiluteRun run(p, obs);
        const double Lx = run.board().geometry().Lx;
        run.run();
        const auto& s = run.summary();
        const double t_last = 4.0 / (0.05 * Lx);
        std::cout << std::format("horizon: stop {}, t_end {:.3f} (last injection near {:.3f}), trapped {}\n", s.stop, s.t_end, t_last, s.trapped);
        CHECK(s.stop == "horizon");
        CHECK(s.trapped == 5 && s.exited == 0);
        CHECK(std::abs(s.t_end - (t_last + 3.0)) < 0.05 * t_last + 0.01);
        double latest = 0.0;
        for (const auto& t : run.trajectories()) {
            CHECK(t.trapped && std::isnan(t.t_exit));
            latest = std::max(latest, t.t_inject);
            CHECK(t.y_end < run.board().geometry().y_inject);   // it fell from the injection height
        }
        CHECK(std::abs(s.t_end - latest - 3.0) < 2e-3);
    }
    {
        hg::Params p = dense_params(base, 5, 5, 0.05);
        p.max_time = 400.0;
        p.rest_window = 0.5;
        p.rest_speed = 1e6;   // every grain counts as at rest: the run ends rest_window after the last injection
        hg::DiluteRun run(p, obs);
        run.run();
        const auto& s = run.summary();
        double latest = 0.0;
        for (const auto& t : run.trajectories()) latest = std::max(latest, t.t_inject);
        std::cout << std::format("rest: stop {}, t_end {:.3f}, last injection {:.3f}\n", s.stop, s.t_end, latest);
        CHECK(s.stop == "rest");
        CHECK(std::abs(s.t_end - latest - 0.5) < 2e-3);
        CHECK(s.trapped == 5);
    }
    {
        hg::Params p = dense_params(base, 5, 5, 0.05);
        p.max_time = 400.0;
        p.rest_window = 0.5;   // real rest speed: falling grains are not at rest, so the run goes on
        hg::DiluteRun run(p, obs);
        for (int k = 0; k < 7000; ++k) run.step();   // t = 7: all fed by t = 5, still falling
        CHECK(run.summary().stop.empty());
        CHECK(run.active() == 5);
    }
    {
        hg::Params p = dense_params(base, 5, 5, 0.05);
        p.max_time = 400.0;
        p.quiet_window = 2.0;   // nothing leaves within 2 of the last injection: the run ends then
        hg::DiluteRun run(p, obs);
        run.run();
        const auto& s = run.summary();
        double latest = 0.0;
        for (const auto& t : run.trajectories()) latest = std::max(latest, t.t_inject);
        std::cout << std::format("quiet: stop {}, t_end {:.3f}, last injection {:.3f}\n", s.stop, s.t_end, latest);
        CHECK(s.stop == "quiet");
        CHECK(std::abs(s.t_end - latest - 2.0) < 2e-3);
    }
    return g_failures == 0 ? 0 : 1;
}
