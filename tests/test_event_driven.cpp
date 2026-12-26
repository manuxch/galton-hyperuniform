// Tests of the event-driven model (event_driven.hpp): root finder, slide, collision rule, no
// missed collisions, energy conservation with e_n = e_t = 1, the injection sequence of the Box2D
// injector, and the trajectory file.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <iostream>
#include <limits>

#include "check.hpp"
#include "event_driven.hpp"
#include "injector.hpp"
#include "lattice.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "random.hpp"
#include "trajectory_io.hpp"

namespace {

hg::Obstacles board_obstacles() {
    hg::LatticeSpec spec;
    spec.spacing = 5.4;
    spec.radius = 0.2;
    spec.columns = 8;
    spec.rows = 12;
    spec.created = "2026-11-03";
    spec.generator_version = "test";
    return hg::parse_obstacles(hg::triangular_lattice(spec), "test lattice");
}

/// Smallest distance from (x, y) to an obstacle centre, periodic images included.
double nearest(const hg::Obstacles& obs, double band_bottom, double x, double y) {
    double best = std::numeric_limits<double>::infinity();
    for (const auto& q : obs.points)
        for (int m = -3; m <= 3; ++m)
            best = std::min(best, std::hypot(x - (q.x + m * obs.Lx), y - (q.y + band_bottom)));
    return best;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: test_event_driven <params.in>\n";
        return 2;
    }
    hg::Params p = hg::read_params(argv[1]);
    const hg::Obstacles obs = board_obstacles();
    p.n_grains = 40;
    p.max_time = 400;
    p.entry_zone = 0.2;
    p.exit_zone = 1.0;
    p.injection_x = 4.5 * 5.4;
    p.injection_spread = 0.5;
    p.sample_depths = {5.0, 20.0, 40.0};
    const double sigma = obs.R + 0.5;

    // Root finder: drop from rest at height h0 above a circle of radius sigma.
    {
        const double h0 = 3.0;
        const std::array<double, 5> c{h0 * h0 - sigma * sigma, 0.0, -h0, 0.0, 0.25};
        const double t = hg::first_entry(c, 0.0, 10.0);
        CHECK(std::abs(t - std::sqrt(2.0 * (h0 - sigma))) < 1e-12);
        CHECK(std::isinf(hg::first_entry(c, 0.0, 0.9 * t)));                  // not yet within the window
        CHECK(std::abs(hg::first_entry(c, 0.0, t) - t) < 1e-12);              // root at the window end
        // Falling just outside and just inside the edge of the circle (x offset sigma +- 1e-6).
        for (const double off : {1e-6, -1e-6}) {
            const double qx = sigma + off;
            const std::array<double, 5> g{qx * qx + h0 * h0 - sigma * sigma, 0.0, -h0, 0.0, 0.25};
            CHECK(std::isinf(hg::first_entry(g, 0.0, 10.0)) == (off > 0));
        }
        // Leaving the circle (outward normal speed): no entry at t = 0.
        const std::array<double, 5> out{0.0, 2.0 * sigma * 0.3, 0.09 - sigma, 0.0, 0.25};
        CHECK(std::isinf(hg::first_entry(out, 0.0, 0.5)));
    }

    // Slide: leaving angle from energy, speed, and time against a quadrature.
    {
        const double s = 0.7, phi0 = 0.3, u0 = 0.2;
        const hg::SlideEnd e = hg::slide_on_circle(s, phi0, u0);
        const double cos_d = (u0 * u0 / s + 2.0 * std::cos(phi0)) / 3.0;
        CHECK(std::abs(std::cos(e.phi) - cos_d) < 1e-12);
        CHECK(std::abs(e.u * e.u / s - cos_d) < 1e-12);  // normal force zero where it leaves
        // t = int s dphi / u(phi), Simpson's rule.
        const int n = 200000;
        const double h = (e.phi - phi0) / n;
        double t = 0.0;
        for (int k = 0; k <= n; ++k) {
            const double ph = phi0 + k * h;
            const double f = s / std::sqrt(u0 * u0 + 2.0 * s * (std::cos(phi0) - std::cos(ph)));
            t += f * (k == 0 || k == n ? 1.0 : (k % 2 ? 4.0 : 2.0));
        }
        t *= h / 3.0;
        std::cout << std::format("slide: phi_d {:.9f}, time {:.9f}, quadrature {:.9f}\n", e.phi, e.time, t);
        CHECK(std::abs(e.time - t) < 1e-6);
        // Below the equator the normal force is already negative: it leaves at once.
        const hg::SlideEnd now = hg::slide_on_circle(s, 1.7, 0.1);
        CHECK(now.time == 0.0 && now.phi == 1.7);
    }

    // The injection sequence is the Box2D injector's.
    {
        const auto xs = hg::event_injection_x(p, obs.Lx);
        hg::Rng rng(p.seed);
        bool same = xs.size() == static_cast<std::size_t>(p.n_grains);
        for (const double x : xs)
            same = same && x == hg::draw_point_injection_x(rng, *p.injection_x, p.injection_spread, obs.Lx);
        CHECK(same);
        hg::Params q = p;
        q.injection_x.reset();
        const auto us = hg::event_injection_x(q, obs.Lx);
        hg::Rng rng2(q.seed);
        bool same_u = true;
        for (const double x : us) same_u = same_u && x == hg::draw_injection_x(rng2, obs.Lx);
        CHECK(same_u);
    }

    const hg::EventBoard board(p, obs);

    // Head-on: a grain released above the centre of a top-row obstacle bounces straight up with
    // e_n times the impact speed.
    {
        hg::Params q = p;
        const hg::EventBoard b(q, obs);
        // The top-row obstacle nearest x = Lx / 2.
        hg::Point top{0.0, -1.0};
        for (const auto& o : obs.points)
            if (o.y > top.y + 1e-9 || (std::abs(o.y - top.y) < 1e-9 && std::abs(o.x - obs.Lx / 2) < std::abs(top.x - obs.Lx / 2)))
                top = o;
        const double cx = top.x, cy = top.y + b.band_bottom();
        const hg::EventModel m{0.35, 0.7, 1e-5};
        hg::Params short_run = q;
        const double v_imp = std::sqrt(2.0 * (b.y_inject() - (cy + sigma)));
        short_run.max_time = v_imp + 0.01;
        const hg::EventBoard bs(short_run, obs);
        std::vector<hg::EventCollision> log;
        hg::EventSummary s;
        (void)bs.run_grain(0, cx, b.y_inject(), m, &log, s);
        CHECK(!log.empty());
        if (!log.empty()) {
            const auto& c = log.front();
            std::cout << std::format("head-on: vy_in {:.12f} (expected {:.12f}), vy_out {:.12f}\n", c.vy_in, -v_imp, c.vy_out);
            CHECK(std::abs(c.vy_in + v_imp) < 1e-9);
            CHECK(std::abs(c.vy_out - 0.35 * v_imp) < 1e-9);
            CHECK(std::abs(c.vx_out) < 1e-12);
            CHECK(std::abs(c.t - v_imp) < 1e-9);
        }
    }

    // Elastic and smooth (e_n = e_t = 1): energy is conserved at every collision, and no slides.
    {
        const hg::EventModel m{1.0, 1.0, 1e-5};
        const hg::EventRun run = hg::run_event_driven(p, obs, m, true);
        double worst = 0.0;
        for (const auto& c : run.collisions) {
            const double e_in = 0.5 * (c.vx_in * c.vx_in + c.vy_in * c.vy_in) + c.y;
            const double e_out = 0.5 * (c.vx_out * c.vx_out + c.vy_out * c.vy_out) + c.y;
            worst = std::max({worst, std::abs(e_in - board.y_inject()), std::abs(e_out - board.y_inject())});
        }
        std::cout << std::format("elastic: {} collisions, largest energy error {:.2e}\n", run.collisions.size(), worst);
        CHECK(!run.collisions.empty());
        CHECK(worst < 1e-9 * board.y_inject());
        CHECK(run.summary.slides == 0);
    }

    // Their coefficients: the rule holds at every bounce, the flights between collisions never enter
    // an obstacle (no missed collision) and end where the next collision is recorded.
    {
        const hg::EventModel m{0.35, 0.7, 1e-5};
        const hg::EventRun run = hg::run_event_driven(p, obs, m, true);
        CHECK(run.summary.exited + run.summary.trapped == p.n_grains);
        CHECK(run.summary.overlaps == 0);
        CHECK(run.summary.collisions == static_cast<long long>(run.collisions.size()));
        long long hits = 0;
        for (const auto& t : run.trajectories) hits += t.hits;
        CHECK(hits == run.summary.collisions);
        double rule = 0.0, gap = 0.0, join = 0.0;
        long checked = 0;
        for (std::size_t k = 0; k < run.collisions.size(); ++k) {
            const auto& c = run.collisions[k];
            const double r = std::hypot(c.rx, c.ry), nx = c.rx / r, ny = c.ry / r;
            gap = std::max(gap, std::abs(r - sigma));
            const double vn_in = c.vx_in * nx + c.vy_in * ny, vn_out = c.vx_out * nx + c.vy_out * ny;
            const double vt_in = -c.vx_in * ny + c.vy_in * nx, vt_out = -c.vx_out * ny + c.vy_out * nx;
            if (!c.slide) rule = std::max({rule, std::abs(vn_out + 0.35 * vn_in), std::abs(vt_out - 0.7 * vt_in)});
            if (c.slide || k + 1 == run.collisions.size() || run.collisions[k + 1].grain != c.grain) continue;
            const auto& d = run.collisions[k + 1];
            const double T = d.t - c.t;
            for (int j = 1; j < 400; ++j) {
                const double tau = T * j / 400.0;
                const double x = c.x + c.vx_out * tau, y = c.y + c.vy_out * tau - 0.5 * tau * tau;
                gap = std::max(gap, std::max(0.0, sigma - nearest(obs, board.band_bottom(), x, y)));
            }
            join = std::max({join, std::abs(c.x + c.vx_out * T - d.x),
                             std::abs(c.y + c.vy_out * T - 0.5 * T * T - d.y)});
            ++checked;
        }
        std::cout << std::format("e_n 0.35, e_t 0.7: {} collisions ({} slides), {} flights checked; rule {:.1e}, "
                                 "overlap {:.1e}, join {:.1e}\n",
                                 run.collisions.size(), run.summary.slides, checked, rule, gap, join);
        CHECK(checked > 100);
        CHECK(rule < 1e-12);
        CHECK(gap < 1e-9);
        CHECK(join < 1e-8);

        // Deterministic, and the trajectory file passes the strict reader.
        const hg::EventRun again = hg::run_event_driven(p, obs, m, false);
        bool same = again.trajectories.size() == run.trajectories.size();
        for (std::size_t i = 0; same && i < run.trajectories.size(); ++i)
            same = again.trajectories[i].dx == run.trajectories[i].dx && again.trajectories[i].hits == run.trajectories[i].hits;
        CHECK(same);
        const auto path = (std::filesystem::temp_directory_path() / "hg_test_event_trajectories.dat").string();
        hg::write_event_trajectories(path, run, p, obs, m, "# program: test\n");
        const hg::TrajectoryFile f = hg::read_trajectory_file(path);
        CHECK(static_cast<int>(f.rows.size()) == p.n_grains);
        CHECK(f.has_times);
        CHECK(f.get("e_n") == "0.35");
        std::filesystem::remove(path);
    }
    return report("event_driven");
}
