// The dilute run: free fall against the integrator's exact solution, a full run on the example
// board (every grain recorded, unwrapped displacement consistent with the exit position, frames
// well formed), trapping at max_time, bit-for-bit determinism with the same seed, and the collision
// record (it leaves the dynamics untouched, matches the hit counts and resolves a head-on impact),
// recycling (n_live: grain i follows the same trajectory as without it, bit for bit).
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>

#include <box2d/box2d.h>

#include "board_builder.hpp"
#include "check.hpp"
#include "injector.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "simulation.hpp"

namespace fs = std::filesystem;

namespace {

std::string slurp(const fs::path& p) {
    std::ifstream in(p);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_simulation <params.in> <example_obstacles.obs>\n";
        return 2;
    }
    hg::Params params = hg::read_params(argv[1]);
    const hg::Obstacles obs = hg::read_obstacles(argv[2]);

    // Free fall in the entry zone: Box2D integrates with symplectic Euler, so after n steps
    // y_n = y_0 - g dt^2 n (n + 1) / 2 exactly (up to round-off), within dt t / 2 of y_0 - g t^2 / 2.
    {
        const hg::Board b(params, obs);
        const double y0 = b.geometry().top - 0.5, dt = params.solver.time_step;
        const b2BodyId g = hg::create_grain(b.world(), params, 3.3, y0);
        const int n = 1000;  // t = 1, a fall of 0.5: stays in the entry zone
        for (int k = 0; k < n; ++k) b2World_Step(b.world(), static_cast<float>(dt), params.solver.sub_steps);
        const double y = b2Body_GetPosition(g).y, t = n * dt;
        // With substeps the scheme is applied per substep of h = dt / s.
        const int s = params.solver.sub_steps;
        const double h = dt / s, m = static_cast<double>(n) * s;
        const double y_euler = y0 - h * h * m * (m + 1.0) / 2.0;
        std::cout << std::format("free fall: y = {:.9f}, symplectic Euler {:.9f}, exact {:.9f}\n", y, y_euler,
                                 y0 - t * t / 2);
        // Box2D keeps velocities in float even with double positions: adding g h = 2.5e-4 to a
        // speed of order 1 is rounded the same way at every substep, which leaves a systematic
        // relative error of ~3e-5 in v after t = 1 and ~4e-6 in the fall. Negligible against the
        // 2 % budget of the restitution calibration, but it sets the tolerances here.
        CHECK(std::abs(y - y_euler) < 1e-5);
        CHECK(std::abs(y - (y0 - t * t / 2)) < dt * t);
        CHECK(std::abs(double(b2Body_GetLinearVelocity(g).y) + t) < 1e-4);
    }

    // Plate drag (plate_damping, plate_angular_damping): Box2D applies, per substep h,
    // v <- -g h + v / (1 + h gamma) and omega <- omega / (1 + h gamma_w). Against that recursion and
    // against the continuous solution v = -(g / gamma)(1 - exp(-gamma t)), omega = omega0 exp(-gamma_w t).
    {
        hg::Params q = params;
        q.plate_damping = 0.5;
        q.plate_angular_damping = 0.3;
        const hg::Board b(q, obs);
        const double y0 = b.geometry().top - 0.5, dt = q.solver.time_step, w0 = 2.0;
        const b2BodyId g = hg::create_grain(b.world(), q, 3.3, y0);
        b2Body_SetAngularVelocity(g, static_cast<float>(w0));
        const int n = 1000, s = q.solver.sub_steps;
        for (int k = 0; k < n; ++k) b2World_Step(b.world(), static_cast<float>(dt), s);
        const double t = n * dt;
        // The recursion as Box2D evaluates it: velocities and the damping factors in float (the
        // rounding of the factor alone accumulates ~1e-4 over 4000 substeps), positions in double.
        const float hf = static_cast<float>(dt) / static_cast<float>(s);
        const float fv = 1.0f / (1.0f + hf * static_cast<float>(q.plate_damping));
        const float fw = 1.0f / (1.0f + hf * static_cast<float>(q.plate_angular_damping));
        float vf = 0.0f, wf = static_cast<float>(w0);
        double y = y0;
        for (int k = 0; k < n * s; ++k) {
            vf = hf * -1.0f + fv * vf;
            y += static_cast<double>(hf) * vf;
            wf = fw * wf;
        }
        const double v = vf, w = wf;
        const double vb = b2Body_GetLinearVelocity(g).y, yb = b2Body_GetPosition(g).y, wb = b2Body_GetAngularVelocity(g);
        const double v_exact = -(1.0 - std::exp(-q.plate_damping * t)) / q.plate_damping;
        std::cout << std::format("plate drag: v = {:.7f} (recursion {:.7f}, exact {:.7f}), omega = {:.7f} (exact {:.7f})\n",
                                 vb, v, v_exact, wb, w0 * std::exp(-q.plate_angular_damping * t));
        CHECK(std::abs(vb - v) < 1e-4);
        CHECK(std::abs(yb - y) < 1e-5);
        CHECK(std::abs(vb - v_exact) < 1e-3);
        CHECK(std::abs(wb - w) < 1e-4 * w0);
        CHECK(std::abs(wb - w0 * std::exp(-q.plate_angular_damping * t)) < 1e-3);
        // Without the keys the dump is unchanged (parameter hashes of older runs stay valid).
        CHECK(hg::dump_params(params).find("plate_damping") == std::string::npos);
        CHECK(hg::dump_params(q).find("plate_damping: 0.5") != std::string::npos);
    }

    // A full run.
    params.n_grains = 60;
    params.max_time = 300;
    params.sample_depths = {2.0, 4.0};
    {
        hg::DiluteRun run(params, obs);
        const hg::RunSummary s = run.run();
        CHECK(s.exited + s.trapped == params.n_grains);
        CHECK(static_cast<int>(run.trajectories().size()) == params.n_grains);
        CHECK(s.forced_wraps == 0);
        CHECK(s.wraps > 0);
        std::set<int> ids;
        double t_prev = 0.0;
        const double Lx = obs.Lx;
        for (const auto& t : run.trajectories()) {
            ids.insert(t.id);
            if (!t.trapped) {
                CHECK(t.t_exit >= t_prev);
                t_prev = t.t_exit;
            }
            // x_exit = x_inject + dx (mod Lx)
            const double r = std::fmod(t.x_inject + t.dx - t.x_exit + 10 * Lx, Lx);
            CHECK(std::min(r, Lx - r) < 1e-9);
            CHECK(t.x_exit >= 0.0 && t.x_exit < Lx);
            CHECK(t.hits >= 1);  // nobody crosses the triangular lattice untouched
            for (const double d : t.dx_depth) CHECK(std::isfinite(d));
            // Time at each depth: present, increasing with depth, not after the exit.
            CHECK(t.t_depth.size() == t.dx_depth.size());
            for (std::size_t k = 0; k < t.t_depth.size(); ++k) {
                CHECK(std::isfinite(t.t_depth[k]) && t.t_depth[k] > 0.0);
                if (k > 0) CHECK(t.t_depth[k] >= t.t_depth[k - 1]);
                if (!t.trapped) CHECK(t.t_depth[k] <= t.t_exit);
            }
        }
        CHECK(static_cast<int>(ids.size()) == params.n_grains);
        std::cout << std::format("full run: {} exited, {} trapped, {} steps, t = {:.2f}, {} wraps\n", s.exited,
                                 s.trapped, s.steps, s.t_end, s.wraps);

        // Frame: 5 lines, the obstacles, no grain left.
        const fs::path frame = fs::temp_directory_path() / "hg_test_frame.xy";
        run.write_frame(frame.string());
        int lines = 0, discs = 0;
        std::istringstream in(slurp(frame));
        for (std::string l; std::getline(in, l);) {
            if (l.starts_with("#")) continue;
            std::istringstream f(l);
            int id = 0, nv = 0;
            f >> id >> nv;
            lines += nv == 2;
            discs += nv == 1;
        }
        CHECK(lines == 5);
        CHECK(discs == static_cast<int>(obs.points.size()) + run.active());
        fs::remove(frame);
    }

    // max_time reached: grains still inside are recorded as trapped.
    {
        hg::Params p = params;
        p.max_time = 2.0;  // they are still in the entry zone
        hg::DiluteRun run(p, obs);
        const hg::RunSummary s = run.run();
        CHECK(s.trapped == p.n_grains && s.exited == 0);
        for (const auto& t : run.trajectories()) CHECK(t.trapped && std::isnan(t.t_exit));
    }

    // Determinism: same seed, same trajectory file (without the provenance header).
    {
        const fs::path a = fs::temp_directory_path() / "hg_test_traj_a.dat";
        const fs::path b = fs::temp_directory_path() / "hg_test_traj_b.dat";
        for (const auto& path : {a, b}) {
            hg::DiluteRun run(params, obs);
            run.run();
            hg::write_trajectories(path.string(), run, params, obs, "");
        }
        CHECK(slurp(a) == slurp(b));
        hg::Params other = params;
        other.seed += 1;
        hg::DiluteRun run(other, obs);
        run.run();
        hg::write_trajectories(b.string(), run, other, obs, "");
        CHECK(slurp(a) != slurp(b));
        fs::remove(a);
        fs::remove(b);
    }

    // Recycling: with n_live grains at a time, grain i starts from the same abscissa and, since
    // grains do not interact, follows the same trajectory as when all are injected at t = 0; times
    // are measured from its injection. Same collision episodes, shifted in steps. A short max_time
    // traps every grain at the same age.
    {
        const auto by_id = [](const hg::DiluteRun& r) {
            std::map<int, hg::Trajectory> m;
            for (const auto& t : r.trajectories()) m[t.id] = t;
            return m;
        };
        const auto episodes = [](const hg::DiluteRun& r) {
            std::vector<std::tuple<int, int, long, double, double, double, double>> e;
            for (const auto& c : r.collisions())
                e.emplace_back(c.grain, c.obstacle, c.step_end - c.step_begin, c.x, c.vx_out, c.vy_out, c.impulse);
            std::sort(e.begin(), e.end());
            return e;
        };
        hg::Params p = params;
        p.output.collision_file = "collisions.dat";
        hg::DiluteRun all(p, obs);
        all.run();
        p.n_live = 7;
        hg::DiluteRun rec(p, obs);
        int most = 0;
        const hg::RunSummary s = rec.run([&](const hg::DiluteRun& r) { most = std::max(most, r.active()); });
        CHECK(most == 7);
        CHECK(s.exited + s.trapped == p.n_grains);
        CHECK(s.t_end > 2.0 * all.summary().t_end);  // the grains went through in turns
        const auto a = by_id(all), b = by_id(rec);
        CHECK(a.size() == b.size());
        int same = 0;
        for (const auto& [id, t] : a) {
            const auto it = b.find(id);
            if (it == b.end()) continue;
            const hg::Trajectory& u = it->second;
            same += t.x_inject == u.x_inject && t.x_exit == u.x_exit && t.dx == u.dx && t.t_exit == u.t_exit &&
                    t.hits == u.hits && t.v_min == u.v_min && t.dx_depth == u.dx_depth && t.t_depth == u.t_depth;
        }
        CHECK(same == p.n_grains);
        CHECK(episodes(all) == episodes(rec));

        p.max_time = 2.0;
        hg::DiluteRun trapped(p, obs);
        const hg::RunSummary st = trapped.run();
        CHECK(st.trapped == p.n_grains);
        CHECK(std::abs(st.t_end - 2.0 * std::ceil(p.n_grains / 7.0)) < 1e-9);  // nine turns of 2
        std::cout << std::format("recycling: n_live 7, {} of {} trajectories identical, t_end {:.2f} against {:.2f}\n",
                                 same, p.n_grains, s.t_end, all.summary().t_end);
    }

    // Collision record: the same trajectories with and without it, one episode per begin-touch,
    // consistent geometry.
    {
        const fs::path a = fs::temp_directory_path() / "hg_test_traj_a.dat";
        const fs::path b = fs::temp_directory_path() / "hg_test_traj_b.dat";
        hg::DiluteRun plain(params, obs);
        plain.run();
        hg::write_trajectories(a.string(), plain, params, obs, "");
        CHECK(plain.collisions().empty());
        hg::Params p = params;
        p.output.collision_file = "collisions.dat";
        hg::DiluteRun run(p, obs);
        run.run();
        hg::write_trajectories(b.string(), run, p, obs, "");
        CHECK(slurp(a) == slurp(b));
        fs::remove(a);
        fs::remove(b);
        long hits = 0;
        for (const auto& t : run.trajectories()) hits += t.hits;
        CHECK(static_cast<long>(run.collisions().size()) == hits);
        const double contact = obs.R + 0.5, dt = p.solver.time_step;
        const double speculative = 4.0 * 0.005 * p.solver.length_units_per_meter;  // 4 B2_LINEAR_SLOP
        double gap_min = 1.0, gap_max = -1.0;
        int incomplete = 0, kicked = 0;
        for (const auto& c : run.collisions()) {
            CHECK(c.obstacle >= 0 && c.obstacle < static_cast<int>(obs.points.size()));  // periodic: no walls
            CHECK(c.step_end > c.step_begin);
            CHECK(c.impulse >= 0.0);
            // A contact begins when the gap at the start of the step is below the speculative
            // distance (4 linear slops). The grain may have moved up to v dt in the previous step
            // without a contact, so the gap can also be an overlap of up to v dt.
            const double gap = std::hypot(c.rx, c.ry) - contact;
            CHECK(gap > -std::hypot(c.vx_in, c.vy_in) * dt - 1e-6 && gap < speculative + 1e-6);
            gap_min = std::min(gap_min, gap);
            gap_max = std::max(gap_max, gap);
            incomplete += !c.complete;
            kicked += c.impulse > 0.0;
        }
        CHECK(incomplete == 0);  // grains leave from the exit zone, away from the obstacles
        CHECK(kicked > static_cast<int>(run.collisions().size()) * 9 / 10);
        std::cout << std::format("collision record: {} episodes, {} with impulse, gap before contact in [{:.2e}, {:.2e}]\n",
                                 run.collisions().size(), kicked, gap_min, gap_max);
    }

    // Head-on impact on the obstacle of the top row closest to the middle: the first episode has
    // the impact parameter 0, a normal impulse (1 + e) v and an outgoing speed e v.
    {
        std::size_t top = 0;
        for (std::size_t k = 0; k < obs.points.size(); ++k) {
            const auto& q = obs.points[k];
            const auto& t = obs.points[top];
            if (q.y > t.y + 1e-9 || (std::abs(q.y - t.y) < 1e-9 && std::abs(q.x - obs.Lx / 2) < std::abs(t.x - obs.Lx / 2)))
                top = k;
        }
        hg::Params p = params;
        p.n_grains = 1;
        p.injection_x = obs.points[top].x;
        p.injection_spread = 0.0;
        p.output.collision_file = "collisions.dat";
        hg::DiluteRun run(p, obs);
        run.run();
        CHECK(!run.collisions().empty());
        const auto& c = run.collisions().front();
        const double e = p.obstacle.restitution, v = -c.vy_in;
        CHECK(c.obstacle == static_cast<int>(top));
        CHECK(std::abs(c.rx) < 1e-9 && std::abs(c.vx_in) < 1e-6);
        CHECK(std::abs(c.impulse - (1.0 + e) * v) < 0.02 * v);
        CHECK(std::abs(c.vy_out - e * v) < 0.02 * v);
        CHECK(std::abs(c.vx_out) < 1e-4 && std::abs(c.w_out) < 1e-3);
        std::cout << std::format("head-on: v_in = {:.4f}, impulse = {:.4f} ((1 + e) v = {:.4f}), v_out = {:.4f}\n", v,
                                 c.impulse, (1.0 + e) * v, c.vy_out);
    }

    return report("simulation");
}
