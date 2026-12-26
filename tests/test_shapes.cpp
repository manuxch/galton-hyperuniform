// Static shapes (hopper, walls, dividers): the file format and its strict validation, parameter rules, the bounce on a polygon and on a
// capsule against the prescribed restitution, and a small hopper fill-and-discharge: no grain crosses a wall, a divider, the floor or
// the closed gate, the number of grains is conserved, the two bin assignments agree where they must, and the run reproduces bit for bit
// with the same seed.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <format>
#include <string>
#include <vector>

#include "check.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "sha256.hpp"
#include "simulation.hpp"
#include "static_shapes.hpp"

namespace {

constexpr double k_lx = 20.0;
constexpr double k_band_bottom = 20.0;   // rho_O = 0.01 -> a = 10; exit_zone 2 -> the obstacle band starts at world y = 20

hg::Obstacles toy_obstacles() {
    const std::string body = "6 2\n14 2\n";
    const std::string txt = "# format: 1\n# generator: test\n# generator_version: 0\n# mode: continuum\n# class: lattice\n# Lx: 20\n# Ly: 10\n"
                            "# boundary: walls_x\n# n_obstacles: 2\n# rho_O: 0.01\n# R: 0.6\n# d_min: 8\n# seed: 0\n# created: 2026-12-05\n"
                            "# sha256_body: " + hg::sha256_hex(body) + "\n# columns: x y\n" + body;
    return hg::parse_obstacles(txt, "toy.obs");
}

std::string shapes_text(const std::vector<std::string>& lines, const std::string& extra = "", const std::string& lx = "20") {
    std::string body;
    for (const auto& l : lines) body += l + "\n";
    return "# format: 1\n# kind: static_shapes\n# generator: test\n# generator_version: 0\n# created: 2026-12-05\n# Lx: " + lx + "\n# n_shapes: " +
           std::to_string(lines.size()) + "\n# sha256_body: " + hg::sha256_hex(body) + "\n" + extra + body;
}

/// Same, but with the digest or the count replaced, to test the checks.
std::string shapes_text_raw(const std::vector<std::string>& lines, const std::string& n, const std::string& sha) {
    std::string body;
    for (const auto& l : lines) body += l + "\n";
    return "# format: 1\n# kind: static_shapes\n# generator: test\n# generator_version: 0\n# created: 2026-12-05\n# Lx: 20\n# n_shapes: " + n +
           "\n# sha256_body: " + (sha.empty() ? hg::sha256_hex(body) : sha) + "\n" + body;
}

hg::StaticShapes parse(const std::string& t) { return hg::parse_static_shapes(t, "test.shapes"); }

hg::Params shape_params(const hg::Params& base, int n, double e_wall, double rate = 0.05) {
    hg::Params p = base;
    p.mode = hg::Mode::Dense;
    p.grain = hg::ContactPair{0.7, 0.3};
    p.feed_rate = rate;
    p.n_grains = n;
    p.n_live = n;
    p.entry_zone = 2.0;
    p.exit_zone = 2.0;
    p.wall = hg::ContactPair{e_wall, 0.3};
    p.obstacle = hg::ContactPair{0.6, 0.3};
    p.sample_depths.clear();
    p.max_time = 300.0;
    p.shapes_file = "toy.shapes";
    return p;
}

/// Bounce of one grain dropped from rest at the height h above a horizontal surface at world y_surf: returns (v_out / v_in, apex ratio).
std::pair<double, double> bounce(const hg::Params& p, const hg::Obstacles& obs, const hg::StaticShapes& sh, double x, double y_surf, double h) {
    hg::DiluteRun run(p, obs, &sh);
    const double y0 = y_surf + 0.5 + h;
    CHECK(run.inject_grain(x, y0) >= 0);
    double vin = 0.0, vout = 0.0, apex = 0.0, ymin = 1e9;
    bool bounced = false;
    for (int i = 0; i < 20000; ++i) {
        if (!run.step()) break;
        double px, py, vx, vy;
        if (!run.grain_state(0, px, py, vx, vy)) break;
        if (!bounced) {
            if (vy < vin) vin = vy;
            if (vy > 0.0 && vin < -1.0) {
                bounced = true;
                vout = vy;
                ymin = py;
            }
        } else {
            apex = std::max(apex, py);
            if (vy < 0.0) break;   // past the apex
        }
    }
    return {vout / -vin, (apex - ymin) / (y0 - ymin)};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: test_shapes <params.in>\n";
        return 2;
    }
    const hg::Params base = hg::read_params(argv[1]);
    const hg::Obstacles obs = toy_obstacles();

    // ---- The format: a valid file, and the checks.
    const std::vector<std::string> ok = {"capsule wall 1 1 5 1 0.5", "polygon wall 4 0 -2 4 -2 4 -1 0 -1", "circle gate 10 10 0.5"};
    {
        const auto s = parse(shapes_text(ok, "# bin_edges: 5 10 15\n# count_line_y: -4.5\n"));
        CHECK(s.shapes.size() == 3 && s.n_gate() == 1);
        CHECK(s.shapes[0].kind == hg::Shape::Kind::Capsule && s.shapes[1].kind == hg::Shape::Kind::Polygon && s.shapes[2].kind == hg::Shape::Kind::Circle);
        CHECK(s.shapes[2].gate && !s.shapes[0].gate);
        CHECK(s.n_bins() == 4 && s.bin_of(-3.0) == 0 && s.bin_of(4.999) == 0 && s.bin_of(5.0) == 1 && s.bin_of(12.0) == 2 && s.bin_of(19.9) == 3);
        CHECK(s.count_line_y && *s.count_line_y == -4.5);
        CHECK(parse(shapes_text(ok)).n_bins() == 0 && parse(shapes_text(ok)).bin_of(3.0) == -1);
    }
    expect_error("bad digest", "sha256_body mismatch", [&] { parse(shapes_text_raw(ok, "3", std::string(64, '0'))); });
    expect_error("bad count", "n_shapes is 4", [&] { parse(shapes_text_raw(ok, "4", "")); });
    expect_error("format 2", "format 2", [&] { std::string t = shapes_text(ok); t.replace(t.find("format: 1"), 9, "format: 2"); parse(t); });
    expect_error("missing key", "'Lx' is missing", [&] { std::string t = shapes_text(ok); t.erase(t.find("# Lx: 20\n"), 9); parse(t); });
    expect_error("kind", "kind must be 'static_shapes'", [&] { std::string t = shapes_text(ok); t.replace(t.find("static_shapes"), 13, "obstacles"); parse(t); });
    expect_error("CR", "CR characters", [&] { parse(shapes_text(ok) + "\r"); });
    expect_error("unknown kind", "unknown kind 'box'", [&] { parse(shapes_text({"box wall 1 1 2 2"})); });
    expect_error("unknown tag", "unknown tag 'door'", [&] { parse(shapes_text({"circle door 1 1 1"})); });
    expect_error("small radius", "below", [&] { parse(shapes_text({"circle wall 1 1 0.001"})); });
    expect_error("degenerate capsule", "closer than", [&] { parse(shapes_text({"capsule wall 1 1 1 1.001 0.5"})); });
    expect_error("capsule arity", "capsule needs", [&] { parse(shapes_text({"capsule wall 1 1 2 2"})); });
    expect_error("non-numeric", "not a finite number", [&] { parse(shapes_text({"circle wall 1 nan 1"})); });
    expect_error("clockwise polygon", "not strictly convex and counter-clockwise", [&] { parse(shapes_text({"polygon wall 4 0 0 0 1 1 1 1 0"})); });
    expect_error("non-convex polygon", "not strictly convex", [&] { parse(shapes_text({"polygon wall 5 0 0 4 0 4 4 2 1 0 4"})); });
    expect_error("collinear polygon", "not strictly convex", [&] { parse(shapes_text({"polygon wall 3 0 0 1 0 2 0"})); });
    expect_error("pentagram", "self-intersecting", [&] { parse(shapes_text({"polygon wall 5 7 5 3.381966 6.175571 5.618034 3.097887 5.618034 6.902113 3.381966 3.824429"})); });
    expect_error("octagram {8/3}", "self-intersecting", [&] { parse(shapes_text({"polygon wall 8 13.0 10.0 7.87868 12.12132 10.0 7.0 12.12132 12.12132 7.0 10.0 12.12132 7.87868 10.0 13.0 7.87868 7.87868"})); });
    CHECK(parse(shapes_text({"polygon wall 5 7 5 5.618034 6.902113 3.381966 6.175571 3.381966 3.824429 5.618034 3.097887"})).shapes.size() == 1);  // regular pentagon
    expect_error("polygon vertex count", "must be an integer in [3, 8]", [&] { parse(shapes_text({"polygon wall 9 0 0 1 0 2 0 3 0 4 0 5 0 6 0 7 0 8 0"})); });
    expect_error("polygon arity", "declares 4 vertices", [&] { parse(shapes_text({"polygon wall 4 0 0 1 0 1 1"})); });
    expect_error("blank line", "blank line", [&] { parse(shapes_text({"circle wall 1 1 1", ""})); });
    expect_error("edges not increasing", "strictly increasing", [&] { parse(shapes_text(ok, "# bin_edges: 5 5\n# count_line_y: 0\n")); });
    expect_error("edge outside", "outside (0, Lx", [&] { parse(shapes_text(ok, "# bin_edges: 5 25\n# count_line_y: 0\n")); });
    expect_error("line without bins", "without bin_edges", [&] { parse(shapes_text(ok, "# count_line_y: 0\n")); });
    expect_error("bins without line", "without count_line_y", [&] { parse(shapes_text(ok, "# bin_edges: 5\n")); });
    // Against the obstacle file.
    expect_error("Lx", "differs from the obstacle file's Lx", [&] { hg::check_against_obstacles(parse(shapes_text(ok, "", "21")), obs); });
    expect_error("overlap pin", "overlaps obstacle 1", [&] { hg::check_against_obstacles(parse(shapes_text({"capsule wall 5 2 9 2 0.5"})), obs); });
    hg::check_against_obstacles(parse(shapes_text(ok)), obs);   // no throw
    {
        const auto s = parse(shapes_text({"polygon wall 4 0 0 4 0 4 2 0 2", "capsule wall 10 0 10 4 0.5"}));
        CHECK(std::abs(hg::shape_distance(s.shapes[0], 2, 1) + 1.0) < 1e-12);     // inside: minus the distance to the nearest edge
        CHECK(std::abs(hg::shape_distance(s.shapes[0], 6, 1) - 2.0) < 1e-12);
        CHECK(std::abs(hg::shape_distance(s.shapes[0], 5, 3) - std::sqrt(2.0)) < 1e-12);
        CHECK(std::abs(hg::shape_distance(s.shapes[1], 11.5, 2) - 1.0) < 1e-12 && std::abs(hg::shape_distance(s.shapes[1], 10, 5) - 0.5) < 1e-12);
    }

    // ---- Parameter rules.
    {
        hg::Params p = shape_params(base, 10, 0.8);
        CHECK(hg::dump_params(p).find("shapes_file: toy.shapes") != std::string::npos);
        CHECK(hg::dump_params(p).find("hopper_fill") == std::string::npos);
        p.hopper_fill = true;
        CHECK(hg::dump_params(p).find("hopper_fill: true") != std::string::npos && hg::dump_params(p).find("hopper_settle_time: 20") != std::string::npos);
        CHECK(hg::dump_params(base).find("shapes_file") == std::string::npos && hg::dump_params(base).find("hopper") == std::string::npos &&
              hg::dump_params(base).find("bins_file") == std::string::npos);
    }

    // ---- The board: a shape outside the box is refused; the gate can be removed.
    {
        const hg::Params p = shape_params(base, 1, 0.8);
        const auto low = parse(shapes_text({"polygon wall 4 0 -21 4 -21 4 -20.5 0 -20.5"}));   // world y = -1 + ... below the absorbing line
        expect_error("below y = 0", "outside the box", [&] { hg::DiluteRun r(p, obs, &low); });
        const auto wide = parse(shapes_text({"capsule wall -5 0 -4 0 0.5"}));
        expect_error("outside in x", "outside the box", [&] { hg::DiluteRun r(p, obs, &wide); });
        const auto none = parse(shapes_text({"capsule wall 1 -10 5 -10 0.5"}));
        expect_error("shapes without shapes_file", "shapes_file is not set", [&] { hg::Params q = p; q.shapes_file.reset(); hg::DiluteRun r(q, obs, &none); });
        expect_error("shapes_file without shapes", "no static shapes were given", [&] { hg::DiluteRun r(p, obs, nullptr); });
        hg::Params q = p;
        q.hopper_fill = true;
        expect_error("hopper_fill without a gate", "no shape tagged 'gate'", [&] { hg::DiluteRun r(q, obs, &none); });
        const auto gated = parse(shapes_text({"capsule gate 1 -10 5 -10 0.5"}));
        expect_error("a gate without hopper_fill", "hopper_fill is off", [&] { hg::DiluteRun r(p, obs, &gated); });
        hg::Params b = p;
        b.output.bins_file = "bins.dat";
        expect_error("bins_file without bins", "declares no bins", [&] { hg::DiluteRun r(b, obs, &none); });
        hg::DiluteRun run(q, obs, &gated);
        CHECK(run.board().n_shapes() == 1);
        CHECK(const_cast<hg::Board&>(run.board()).open_gate() == 1 && const_cast<hg::Board&>(run.board()).open_gate() == 0);
    }

    // ---- Bounce against the prescribed restitution (analytic limit): a horizontal polygon, a horizontal capsule, a vertical capsule.
    {
        const auto floor_poly = parse(shapes_text({"polygon wall 4 -0.5 -16 20.5 -16 20.5 -15 -0.5 -15"}));
        const auto floor_caps = parse(shapes_text({"capsule wall 1 -15.5 19 -15.5 0.5"}));
        const double y_surf = -15.0 + k_band_bottom;
        for (const double e : {0.8, 1.0}) {
            const hg::Params p = shape_params(base, 1, e);
            for (const auto* sh : {&floor_poly, &floor_caps}) {
                const auto [ratio, apex] = bounce(p, obs, *sh, 10.0, y_surf, 5.0);
                std::cout << std::format("bounce e = {}: v_out/v_in = {:.4f}, apex ratio {:.4f} (expected {:.4f})\n", e, ratio, apex, e * e);
                CHECK(std::abs(ratio - e) < 0.02);
                CHECK(std::abs(apex - e * e) < 0.03);
            }
        }
    }
    {   // horizontal impact on a vertical divider: |vx| after / before = e
        const auto wall = parse(shapes_text({"capsule wall 12 -15 12 5 0.5", "polygon wall 4 -0.5 -16 20.5 -16 20.5 -15 -0.5 -15"}));
        const hg::Params p = shape_params(base, 1, 0.8);
        hg::DiluteRun run(p, obs, &wall);
        CHECK(run.inject_grain(8.0, 5.0 + k_band_bottom, 3.0, 0.0) >= 0);
        double vin = 0.0, vout = 0.0;
        for (int i = 0; i < 5000; ++i) {
            if (!run.step()) break;
            double x, y, vx, vy;
            if (!run.grain_state(0, x, y, vx, vy)) break;
            if (vout == 0.0 && vx > 0.0) vin = vx;
            if (vx < 0.0 && vout == 0.0) { vout = -vx; break; }
        }
        std::cout << std::format("divider: |vx| {:.4f} -> {:.4f}, ratio {:.4f}\n", vin, vout, vout / vin);
        CHECK(std::abs(vout / vin - 0.8) < 0.02);
    }

    {   // no tunnelling: a grain shot at 100 d/tau (0.1 d per step) at a 1 d thick divider, and straight down at the 1 d floor, is stopped
        const auto wall = parse(shapes_text({"capsule wall 12 -15 12 5 0.5", "polygon wall 4 -0.5 -16 20.5 -16 20.5 -15 -0.5 -15"}));
        const hg::Params p = shape_params(base, 2, 0.8);
        hg::DiluteRun run(p, obs, &wall);
        CHECK(run.inject_grain(8.0, -5.0 + k_band_bottom, 100.0, 0.0) >= 0);
        CHECK(run.inject_grain(3.0, 20.0 + k_band_bottom, 0.0, -100.0) >= 0);
        double xmax = 0.0, ymin = 1e9;
        for (int i = 0; i < 3000; ++i) {
            if (!run.step()) break;
            double x, y, vx, vy;
            if (run.grain_state(0, x, y, vx, vy)) xmax = std::max(xmax, x);
            if (run.grain_state(1, x, y, vx, vy)) ymin = std::min(ymin, y);
        }
        std::cout << std::format("no tunnelling at 100 d/tau: largest x of the grain shot at the divider {:.3f} (divider face at 11.5), lowest y of the grain shot at the floor {:.3f} (floor top at {:.1f})\n",
                                 xmax, ymin, -15.0 + k_band_bottom);
        CHECK(xmax < 11.5 - 0.5 + 0.05);
        CHECK(ymin > -15.0 + k_band_bottom + 0.5 - 0.15);   // soft contact: 0.1 d per step at this speed
        CHECK(run.summary().exited == 0);
    }

    // ---- Hopper fill and discharge: V walls, a gate at the neck, a floor, three dividers; 30 grains, 4 bins.
    const std::vector<std::string> hopper = {
        "capsule wall -1 26 7.5 14 0.5",     // left V wall (ends at the neck with a round tip)
        "capsule wall 21 26 12.5 14 0.5",    // right V wall
        "capsule gate 7 14 13 14 0.3",       // closes the orifice (4 d clear between the round tips)
        "polygon wall 4 -0.5 -16 20.5 -16 20.5 -15 -0.5 -15",   // floor, top at file y = -15
        "capsule wall 5 -5 5 -15 0.5", "capsule wall 10 -5 10 -15 0.5", "capsule wall 15 -5 15 -15 0.5"};   // dividers, tips at y = -4.5
    const auto hop = parse(shapes_text(hopper, "# bin_edges: 5 10 15\n# count_line_y: -4.5\n"));
    hg::check_against_obstacles(hop, obs);
    const int n = 30;
    const auto run_hopper = [&](std::uint64_t seed, bool check, long* steps_out = nullptr) {
        hg::Params p = shape_params(base, n, 0.61, 1.0 / k_lx);   // 1 grain per tau
        p.seed = seed;
        p.hopper_fill = true;
        p.hopper_settle_time = 15.0;
        p.injection_x = 10.0;
        p.injection_spread = 9.0;
        p.rest_window = 10.0;
        p.rest_speed = 0.02;   // a lone grain rolls along the floor of a bin at ~3e-3 for ever (no rolling resistance): rest means slower than 0.02
        p.max_time = 400.0;
        hg::DiluteRun run(p, obs, &hop);
        const hg::StaticShapes& sh = *run.shapes();
        const double gate_top_world = 14.3 + k_band_bottom;
        double t_last_feed = 0.0;
        long last_fed = 0;
        while (run.step()) {
            if (run.summary().fed != last_fed) {
                last_fed = run.summary().fed;
                t_last_feed = run.time();
            }
            if (!check || run.steps() % 20 != 0) continue;
            // Conservation: every grain is in the world (nothing has left: the exit line is below the floor)
            CHECK(run.active() + run.finished() == static_cast<int>(run.summary().fed));
            CHECK(run.summary().exited == 0);
            for (std::size_t s = 0; s < static_cast<std::size_t>(n); ++s) {
                double x, y, vx, vy;
                if (!run.grain_state(s, x, y, vx, vy)) continue;
                CHECK(x > 0.0 && x < k_lx);
                if (run.filling()) CHECK(y > gate_top_world + 0.5 - 0.1);   // nobody crosses the closed gate
                for (std::size_t i = 0; i < sh.shapes.size(); ++i) {
                    if (sh.shapes[i].gate && !run.filling()) continue;
                    // no grain inside a shape (penetration of the soft contact below 0.05 d)
                    const double d = hg::shape_distance(sh.shapes[i], x, y - k_band_bottom);
                    if (!(d > 0.5 - 0.05)) {
                        CHECK(d > 0.5 - 0.05);
                        std::cerr << std::format("grain {} at ({:.3f}, {:.3f}) is {:.3f} from shape {} at t = {:.2f}\n", s, x, y, d, i + 1, run.time());
                        return run;
                    }
                }
            }
        }
        if (steps_out) *steps_out = run.steps();
        // the gate opened hopper_settle_time after the last injection
        CHECK(std::abs(run.summary().t_release - t_last_feed - 15.0) < 0.01);
        CHECK(run.summary().gate_removed == 1 && !run.filling());
        return run;
    };
    long steps_a = 0;
    const hg::DiluteRun a = run_hopper(5, true, &steps_a);
    std::cout << std::format("hopper: stop {}, t_end {:.1f}, t_release {:.2f}, largest speed at release {:.3g}, fed {}, trapped {}, exited {}\n",
                             a.summary().stop, a.summary().t_end, a.summary().t_release, a.summary().release_max_speed, a.summary().fed,
                             a.summary().trapped, a.summary().exited);
    CHECK(a.summary().stop == "rest");                       // the run reaches rest on its own
    CHECK(a.summary().fed == n && a.summary().exited == 0 && a.summary().trapped == n);   // number of grains conserved, no re-injection
    CHECK(a.trajectories().size() == static_cast<std::size_t>(n));
    {
        std::vector<int> entry(4, 0), rest(4, 0);
        int mismatch = 0, never = 0;
        for (const auto& t : a.trajectories()) {
            if (t.bin_entry < 0) { ++never; continue; }
            ++entry[static_cast<std::size_t>(t.bin_entry)];
            const double line_world = -4.5 + k_band_bottom;
            CHECK(t.y_end < line_world);                              // a grain that crossed the line stays below (the dividers are tall)
            CHECK(t.x_cross > 0.0 && t.x_cross < k_lx && std::isfinite(t.t_cross));
            const int b = a.shapes()->bin_of(t.x_exit);
            ++rest[static_cast<std::size_t>(b)];
            if (b != t.bin_entry) ++mismatch;
            // the grain rests in its bin: its centre is at least a radius from the dividers
            const double x = t.x_exit;
            for (const double xd : {5.0, 10.0, 15.0}) CHECK(std::abs(x - xd) > 0.5 + 0.5 - 0.05);
        }
        int sum = 0;
        for (int i = 0; i < 4; ++i) sum += entry[static_cast<std::size_t>(i)];
        std::cout << std::format("bins (entry): {} {} {} {}; never crossed {}; entry != rest for {}\n", entry[0], entry[1], entry[2], entry[3], never, mismatch);
        CHECK(sum + never == n && never == 0);                  // all 30 grains reach a bin
        CHECK(mismatch == 0);                                   // the two assignments agree: a grain does not leave its bin
        CHECK(entry == rest);
    }

    // ---- Reproducibility with a fixed seed (bit for bit) and dependence on the seed.
    {
        const hg::DiluteRun b = run_hopper(5, false);
        const hg::DiluteRun c = run_hopper(6, false);
        CHECK(a.trajectories().size() == b.trajectories().size());
        bool same = a.trajectories().size() == b.trajectories().size(), differs = false;
        for (std::size_t i = 0; same && i < a.trajectories().size(); ++i) {
            const auto &x = a.trajectories()[i], &y = b.trajectories()[i];
            same = x.id == y.id && std::memcmp(&x.x_exit, &y.x_exit, sizeof(double)) == 0 && std::memcmp(&x.y_end, &y.y_end, sizeof(double)) == 0 &&
                   x.bin_entry == y.bin_entry && std::memcmp(&x.x_cross, &y.x_cross, sizeof(double)) == 0;
        }
        CHECK(same);
        CHECK(a.steps() == b.steps());
        for (std::size_t i = 0; i < a.trajectories().size() && i < c.trajectories().size(); ++i)
            if (a.trajectories()[i].x_exit != c.trajectories()[i].x_exit) differs = true;
        CHECK(differs);
    }
    return report("shapes");
}
