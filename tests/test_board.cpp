// board_builder, periodic, collision_filter and injector: their acceptance criteria.
//   - board_builder: a grain that crosses the periodic edge sees the same local environment as
//     before crossing (translation invariance of the whole periodic system);
//   - periodic: momentum and energy conserved in the jump, no duplicated impulses from the images;
//   - collision_filter: two overlapping grains exchange no impulse in dilute mode, and do in dense;
//   - injector: Kolmogorov–Smirnov uniformity of 10^5 injection abscissae.
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

#include <box2d/box2d.h>

#include "board_builder.hpp"
#include "box2d_util.hpp"
#include "check.hpp"
#include "injector.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "periodic.hpp"
#include "random.hpp"

namespace {

/// Advances the world one step and wraps the grains.
void step(const hg::Board& b, const hg::Params& p, const std::vector<b2BodyId>& grains) {
    b2World_Step(b.world(), static_cast<float>(p.solver.time_step), p.solver.sub_steps);
    if (b.geometry().boundary == hg::Boundary::PeriodicX)
        for (const auto g : grains) hg::wrap_x(g, b.geometry().Lx);
}

double periodic_dx(double a, double b, double Lx) {
    double d = std::fmod(a - b, Lx);
    if (d > Lx / 2) d -= Lx;
    if (d < -Lx / 2) d += Lx;
    return d;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_board <params.in> <example_obstacles.obs>\n";
        return 2;
    }
    const hg::Params params = hg::read_params(argv[1]);
    const hg::Obstacles obs = hg::read_obstacles(argv[2]);

    // Geometry and ghost images.
    {
        const hg::Board b(params, obs);
        const auto& g = b.geometry();
        const double a = obs.spacing();
        CHECK(std::abs(g.band_bottom - params.exit_zone * a) < 1e-12);
        CHECK(std::abs(g.band_top - g.band_bottom - obs.Ly) < 1e-12);
        CHECK(std::abs(g.y_inject - (g.band_top + params.entry_zone * a - 0.5)) < 1e-12);
        int expected = 0;
        for (const auto& q : obs.points) expected += (q.x < g.ghost_margin) + (q.x > obs.Lx - g.ghost_margin);
        CHECK(b.n_obstacles() == static_cast<int>(obs.points.size()));
        CHECK(b.n_ghosts() == expected);
        CHECK(expected > 0);
    }

    // Translation invariance across the periodic edge. Board B is board A with every obstacle moved
    // by s = Lx/2 (mod Lx); a grain launched at x in A and at x + s in B must follow the same path,
    // although only one of the two crosses the edge at any given time. With double-precision
    // positions and s a multiple of the obstacle tile (8 d), the two runs are identical to the bit;
    // with float positions they drift apart by ~1e-3 within t = 8.
    {
        hg::Obstacles shifted = obs;
        const double s = obs.Lx / 2;
        for (auto& q : shifted.points) q.x = std::fmod(q.x + s, obs.Lx);
        const hg::Board A(params, obs), B(params, shifted);
        const double Lx = obs.Lx;
        const std::vector<double> x0 = {0.05, 0.3, 0.9, 1.6, Lx - 0.05, Lx - 0.4, Lx - 1.1};
        std::vector<b2BodyId> ga, gb;
        for (const double x : x0) {
            // A small sideways velocity makes the grains cross the edge several times.
            ga.push_back(hg::create_grain(A.world(), params, x, A.geometry().y_inject, 0.7, 0.0));
            gb.push_back(hg::create_grain(B.world(), params, std::fmod(x + s, Lx), B.geometry().y_inject, 0.7, 0.0));
        }
        int crossings = 0;
        double worst = 0.0;
        const int steps = 8000;  // t = 8: through the entry zone and into the band
        for (int k = 0; k < steps; ++k) {
            for (const auto g : ga) crossings += (b2Body_GetPosition(g).x < 0.05 || b2Body_GetPosition(g).x > Lx - 0.05);
            step(A, params, ga);
            step(B, params, gb);
            for (std::size_t i = 0; i < ga.size(); ++i) {
                const auto pa = b2Body_GetPosition(ga[i]), pb = b2Body_GetPosition(gb[i]);
                const double dx = periodic_dx(pb.x, pa.x + s, Lx);
                worst = std::max({worst, std::abs(dx), std::abs(double(pb.y) - pa.y)});
            }
        }
        std::cout << std::format("translation invariance: worst deviation {:.3e} over {} steps, {} edge contacts\n",
                                 worst, steps, crossings);
        CHECK(crossings > 0);
        CHECK(worst < 1e-9);
    }

    // Periodic jump: velocity (hence momentum and energy) unchanged, position moved by Lx.
    {
        const hg::Board b(params, obs);
        const double Lx = obs.Lx;
        // Above the band, with no gravity: free flight across the edge.
        b2World_SetGravity(b.world(), {0.0f, 0.0f});
        const b2BodyId g = hg::create_grain(b.world(), params, Lx - 0.002, b.geometry().top + 3.0, 1.3, 0.0);
        const b2Vec2 v0 = b2Body_GetLinearVelocity(g);
        bool wrapped = false;
        for (int k = 0; k < 10; ++k) {
            b2World_Step(b.world(), static_cast<float>(params.solver.time_step), params.solver.sub_steps);
            wrapped |= (hg::wrap_x(g, Lx) != hg::Wrap::None);
        }
        const b2Vec2 v1 = b2Body_GetLinearVelocity(g);
        const auto pos = b2Body_GetPosition(g);
        CHECK(wrapped);
        CHECK(v1.x == v0.x && v1.y == v0.y);
        CHECK(b2Body_GetAngularVelocity(g) == 0.0f);
        CHECK(pos.x >= 0.0f && pos.x < 0.02f);
    }

    // A grain a hair left of 0, closer than the resolution of x at Lx: its reduced position Lx - d
    // rounds to Lx and becomes 0, so it barely moves and no jump may be counted. Counting one by the
    // side it left (as before 04/11/2026) shifted its dx by a whole Lx; with float positions this
    // hit ~1 % of the crossings.
    {
        const hg::Board b(params, obs);
        const double Lx = obs.Lx;
        const double x0 = -0.25 * Lx * std::numeric_limits<hg::pos_t>::epsilon();
        const b2BodyId g = hg::create_grain(b.world(), params, x0, b.geometry().top + 3.0, 0.0, 0.0);
        const double before = b2Body_GetPosition(g).x;
        CHECK(before < 0.0);
        CHECK(hg::wrap_x(g, Lx) == hg::Wrap::Wrapped);
        const double after = b2Body_GetPosition(g).x;
        CHECK(after >= 0.0 && after < Lx);
        CHECK(hg::jump_count(before, after, Lx) == 0);
        CHECK(hg::jump_count(-0.01, Lx - 0.01, Lx) == 1 && hg::jump_count(Lx + 0.01, 0.01, Lx) == -1);
    }

    // No duplicated impulse from the images: a grain hitting an obstacle that lies across the edge
    // bounces exactly as a grain hitting the same obstacle in the middle of the box.
    {
        const hg::Board b(params, obs);
        b2World_SetGravity(b.world(), {0.0f, 0.0f});
        const auto& g = b.geometry();
        // Obstacle at x = 0 (first row of the example) and one at x = 8 in the same row.
        const double yrow = g.band_bottom;
        const b2BodyId edge = hg::create_grain(b.world(), params, 0.0, yrow - 1.5, 0.0, 1.0);
        const b2BodyId mid = hg::create_grain(b.world(), params, 8.0, yrow - 1.5, 0.0, 1.0);
        for (int k = 0; k < 2000; ++k) {
            b2World_Step(b.world(), static_cast<float>(params.solver.time_step), params.solver.sub_steps);
            hg::wrap_x(edge, g.Lx);
            hg::wrap_x(mid, g.Lx);
        }
        const b2Vec2 ve = b2Body_GetLinearVelocity(edge), vm = b2Body_GetLinearVelocity(mid);
        CHECK(std::abs(ve.y - vm.y) < 1e-6 && std::abs(ve.x - vm.x) < 1e-6);
        CHECK(std::abs(vm.y + params.obstacle.restitution) < 1e-4);  // head-on bounce, e = 0.5
    }

    // Collision filter: two overlapping grains, no gravity, above the band.
    for (const hg::Mode mode : {hg::Mode::Dilute, hg::Mode::Dense}) {
        hg::Params p = params;
        p.mode = mode;
        p.grain = hg::ContactPair{0.5, 0.3};
        const hg::Board b(p, obs);
        b2World_SetGravity(b.world(), {0.0f, 0.0f});
        const double y = b.geometry().top + 3.0;
        const b2BodyId g1 = hg::create_grain(b.world(), p, 5.0, y);
        const b2BodyId g2 = hg::create_grain(b.world(), p, 5.6, y);
        for (int k = 0; k < 500; ++k)
            b2World_Step(b.world(), static_cast<float>(p.solver.time_step), p.solver.sub_steps);
        // Box2D 3 resolves overlap by moving positions (soft step, relax stage), without leaving a
        // residual velocity, so the test looks at the distance.
        const double dist = std::abs(double(b2Body_GetPosition(g2).x) - b2Body_GetPosition(g1).x);
        if (mode == hg::Mode::Dilute) CHECK(dist == 0.6000000000000005 || std::abs(dist - 0.6) < 1e-12);
        else {
            std::cout << std::format("dense: distance after overlap recovery {:.4f}\n", dist);
            CHECK(dist > 0.9);
        }
    }

    // Side walls: a grain thrown at a wall stays inside [0, Lx].
    {
        hg::Obstacles walled = obs;
        walled.boundary = hg::Boundary::WallsX;
        const hg::Board b(params, walled);
        CHECK(b.n_ghosts() == 0);
        b2World_SetGravity(b.world(), {0.0f, 0.0f});
        // In the entry zone, which is free of obstacles and within the height of the walls.
        const b2BodyId g = hg::create_grain(b.world(), params, 1.0, b.geometry().top - 2.0, -2.0, 0.0);
        double xmin = 1e9;
        for (int k = 0; k < 2000; ++k) {
            b2World_Step(b.world(), static_cast<float>(params.solver.time_step), params.solver.sub_steps);
            xmin = std::min<double>(xmin, b2Body_GetPosition(g).x);
        }
        CHECK(xmin > 0.5 - 0.01);                          // the wall stopped it at one radius
        CHECK(b2Body_GetLinearVelocity(g).x > 0.0f);       // and it bounced back
    }

    // Injector: KS uniformity of 10^5 abscissae, and the dilute injection itself.
    {
        hg::Rng rng(params.seed);
        const double Lx = obs.Lx;
        std::vector<double> u(100000);
        for (auto& x : u) {
            x = hg::draw_injection_x(rng, Lx) / Lx;
            CHECK(x >= 0.0 && x < 1.0);
        }
        std::sort(u.begin(), u.end());
        double D = 0.0;
        const auto n = static_cast<double>(u.size());
        for (std::size_t i = 0; i < u.size(); ++i)
            D = std::max({D, static_cast<double>(i + 1) / n - u[i], u[i] - static_cast<double>(i) / n});
        const double critical = 1.63 / std::sqrt(n);  // 1 % level
        std::cout << std::format("injector: KS D = {:.4e}, 1% critical value {:.4e}\n", D, critical);
        CHECK(D < critical);

        const hg::Board b(params, obs);
        hg::Rng rng2(params.seed);
        const auto grains = hg::inject_dilute(b, params, rng2);
        CHECK(static_cast<int>(grains.size()) == params.n_grains);
        for (const auto& gr : grains) {
            const auto pos = b2Body_GetPosition(gr.body);
            CHECK(pos.x >= 0.0f && pos.x < static_cast<float>(Lx));
            CHECK(std::abs(pos.y - b.geometry().y_inject) < 1e-5);
            CHECK(std::abs(b2Body_GetMass(gr.body) - 1.0f) < 1e-5);
        }
        // Same seed, same abscissae.
        hg::Rng rng3(params.seed);
        CHECK(hg::draw_injection_x(rng3, Lx) == grains.front().x_inject);
    }

    // Point injection: inside [x0 - s, x0 + s], uniform (mean and variance), wrapped across the
    // periodic edge, and rejected outside the domain.
    {
        const double Lx = obs.Lx;
        hg::Rng rng(params.seed);
        double sum = 0, sum2 = 0;
        const int n = 100000;
        for (int i = 0; i < n; ++i) {
            const double x = hg::draw_point_injection_x(rng, 5.0, 0.5, Lx);
            CHECK(x >= 4.5 && x <= 5.5);
            sum += x - 5.0, sum2 += (x - 5.0) * (x - 5.0);
        }
        CHECK(std::abs(sum / n) < 0.005);
        CHECK(std::abs(sum2 / n - 0.25 / 3) < 0.002);
        bool low = false, high = false;
        for (int i = 0; i < 1000; ++i) {
            const double x = hg::draw_point_injection_x(rng, 0.2, 0.5, Lx);
            CHECK(x >= 0.0 && x < Lx);
            low = low || x < 0.7;
            high = high || x > Lx - 0.3 - 1e-12;
        }
        CHECK(low && high);

        hg::Params pp = params;
        pp.injection_x = 3.0;
        pp.injection_spread = 0.0;
        const hg::Board b(pp, obs);
        hg::Rng r(1);
        for (const auto& gr : hg::inject_dilute(b, pp, r)) CHECK(gr.x_inject == 3.0);
        pp.injection_x = Lx;
        hg::Rng r2(1);
        expect_error("injection_x = Lx", "outside [0, Lx", [&] { (void)hg::inject_dilute(b, pp, r2); });
    }

    return report("board");
}
