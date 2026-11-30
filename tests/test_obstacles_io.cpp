// Obstacle file reader: the example of the specification is accepted, and each of the eight rules
// of the specification rejects a file built to break it. Includes the acceptance criterion of the
// module: an overlap across the periodic boundary is detected.
#include <cmath>
#include <format>
#include <random>
#include <string>
#include <vector>

#include "check.hpp"
#include "obstacles_io.hpp"
#include "sha256.hpp"
#include "text.hpp"

namespace {

struct Spec {
    double Lx = 10.0, Ly = 10.0, R = 0.2;
    std::string boundary = "periodic_x";
    std::string mode = "continuum";
    std::string cls = "rsa";
    std::string extra;               // extra header lines, each "# key: value\n"
    std::vector<hg::Point> pts;
};

/// A file that is valid by construction (unless the points themselves break a rule): every derived
/// header value is computed from the body exactly as written.
std::string build(const Spec& s) {
    std::string body;
    for (const auto& p : s.pts) body += hg::format_double(p.x) + " " + hg::format_double(p.y) + "\n";
    const double rho = static_cast<double>(s.pts.size()) / (s.Lx * s.Ly);
    const double dmin = hg::min_center_distance(s.pts, s.Lx, s.Ly, s.boundary == "periodic_x");
    std::string h;
    const auto kv = [&](const std::string& k, const std::string& v) { h += "# " + k + ": " + v + "\n"; };
    kv("format", "1");
    kv("generator", "test");
    kv("generator_version", "0");
    kv("mode", s.mode);
    kv("class", s.cls);
    kv("Lx", hg::format_double(s.Lx));
    kv("Ly", hg::format_double(s.Ly));
    kv("boundary", s.boundary);
    kv("n_obstacles", std::to_string(s.pts.size()));
    kv("rho_O", hg::format_double(rho));
    kv("R", hg::format_double(s.R));
    kv("d_min", hg::format_double(dmin));
    kv("seed", "0");
    kv("created", "2026-10-23");
    kv("sha256_body", hg::sha256_hex(body));
    return h + s.extra + body;
}

std::string replace(std::string text, const std::string& from, const std::string& to) {
    const auto pos = text.find(from);
    if (pos == std::string::npos) throw std::logic_error("test bug: '" + from + "' not found");
    return text.replace(pos, from.size(), to);
}

Spec square_grid() {
    Spec s;
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) s.pts.push_back({1.0 + 2.0 * i, 1.0 + 2.0 * j});
    return s;
}

void expect_reject(const std::string& label, const std::string& fragment, const std::string& text) {
    expect_error(label, fragment, [&] { (void)hg::parse_obstacles(text, label); });
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: test_obstacles_io <example_obstacles.obs>\n";
        return 2;
    }

    // The example of the specification is valid.
    try {
        const hg::Obstacles o = hg::read_obstacles(argv[1]);
        CHECK(o.points.size() == 64);
        CHECK(o.cls == "lattice");
        CHECK(o.boundary == hg::Boundary::PeriodicX);
        CHECK(std::abs(o.spacing() - 1.0 / std::sqrt(o.rho_O)) < 1e-15);
        CHECK(o.warnings.empty());
    } catch (const std::exception& e) {
        ++g_failures;
        std::cerr << "example rejected: " << e.what() << '\n';
    }

    // A well-formed file built here is accepted.
    const Spec grid = square_grid();
    const std::string good = build(grid);
    try {
        const auto o = hg::parse_obstacles(good, "grid");
        CHECK(o.points.size() == 25);
        CHECK(std::abs(o.d_min - 2.0) < 1e-12);
    } catch (const std::exception& e) {
        ++g_failures;
        std::cerr << "grid rejected: " << e.what() << '\n';
    }

    // Acceptance criterion: an overlap across the periodic boundary. Two obstacles at x = 0.1 and
    // x = Lx - 0.1 are 0.2 apart by minimum image, less than 2R = 0.4. The same file with side
    // walls is valid, because then they are Lx - 0.2 apart.
    {
        Spec s;
        s.pts = {{0.1, 5.0}, {9.9, 5.0}};
        s.boundary = "walls_x";
        const std::string walls = build(s);  // d_min measured with walls: 9.8
        try {
            (void)hg::parse_obstacles(walls, "walls");
        } catch (const std::exception& e) {
            ++g_failures;
            std::cerr << "walls_x pair rejected: " << e.what() << '\n';
        }
        // Declared periodic, with d_min consistent with the minimum image: overlap (rule 7).
        s.boundary = "periodic_x";
        expect_reject("periodic overlap", "obstacles overlap", build(s));
        // Declared periodic but with the d_min of the walled file: rule 6 catches it first.
        expect_reject("periodic d_min", "measured minimum distance (periodic_x)",
                      replace(walls, "boundary: walls_x", "boundary: periodic_x"));
    }

    // Rule 1: format and required keys.
    expect_reject("format", "format 2 is not supported", replace(good, "# format: 1", "# format: 2"));
    expect_reject("missing key", "required header key 'seed'", replace(good, "# seed: 0\n", ""));
    expect_reject("class", "unknown class", replace(good, "# class: rsa", "# class: random"));
    expect_reject("boundary", "boundary must be", replace(good, "periodic_x", "periodic_y"));
    {
        Spec s = grid;
        s.cls = "stealthy";
        expect_reject("stealthy without K", "class stealthy requires K", build(s));
        s.extra = "# K: 1.5\n# n_constrained_modes: 12\n";
        expect_reject("stealthy without convention", "requires chi_convention", build(s));
        s.extra += "# chi_convention: point_pattern\n# chi: 0.25\n";
        try {
            const auto o = hg::parse_obstacles(build(s), "stealthy");
            CHECK(o.kappa() && std::abs(*o.kappa() - 1.5 * 2.0 / (2.0 * std::acos(-1.0))) < 1e-12);
        } catch (const std::exception& e) {
            ++g_failures;
            std::cerr << "stealthy rejected: " << e.what() << '\n';
        }
        s.extra = "# columns: x y r\n";
        s.cls = "rsa";
        expect_reject("three columns", "requires a common radius", build(s));
    }

    // Rule 2: record count.
    expect_reject("count", "n_obstacles is 26 but the body has 25",
                  replace(good, "# n_obstacles: 25", "# n_obstacles: 26"));

    // Rule 3: checksum. Changing one digit of the body keeps everything else consistent.
    expect_reject("checksum", "sha256_body mismatch", replace(good, "9 9\n", "9 9.0\n"));

    // Rule 4: density.
    expect_reject("density", "difference", replace(good, "# rho_O: 0.25", "# rho_O: 0.250000002"));

    // Rule 5: domain.
    {
        Spec s = grid;
        s.pts.back() = {10.0, 9.0};  // x = Lx is outside [0, Lx)
        expect_reject("domain", "outside [0, Lx)", build(s));
    }

    // Rule 6: radius and declared d_min.
    expect_reject("R", "R must be > 0", replace(good, "# R: 0.2", "# R: 0"));
    expect_reject("d_min", "d_min is 2.1", replace(good, "# d_min: 2", "# d_min: 2.1"));

    // Rule 8: lattice positions.
    {
        Spec s = grid;
        s.mode = "lattice";
        s.extra = "# lattice_constant: 1\n";
        try {
            (void)hg::parse_obstacles(build(s), "lattice");
        } catch (const std::exception& e) {
            ++g_failures;
            std::cerr << "lattice rejected: " << e.what() << '\n';
        }
        s.pts[3].x += 0.5;
        expect_reject("lattice", "is not on the lattice", build(s));
        s.extra.clear();
        expect_reject("lattice constant", "requires lattice_constant", build(s));
    }

    // Body syntax and line endings.
    expect_reject("CR", "line endings", replace(good, "1 1\n", "1 1\r\n"));
    expect_reject("body", "expected a body record", replace(good, "1 1\n", "1 1 1\n"));

    // Warning for a negative free gap: a = 2, so R = 0.6 gives gamma = 2 - 1.2 - 1 < 0.
    {
        Spec s = grid;
        s.R = 0.6;
        const auto o = hg::parse_obstacles(build(s), "clogging");
        CHECK(o.warnings.size() == 1);
    }

    // The cell list agrees with brute force on random patterns, periodic and walled.
    {
        std::mt19937_64 rng(42);
        for (int trial = 0; trial < 20; ++trial) {
            const double Lx = 5.0 + trial * 3.0, Ly = 4.0 + (trial % 5) * 7.0;
            std::uniform_real_distribution<double> ux(0.0, Lx), uy(0.0, Ly);
            std::vector<hg::Point> pts(static_cast<std::size_t>(10 + trial * 37));
            for (auto& p : pts) p = {ux(rng), uy(rng)};
            for (const bool periodic : {true, false}) {
                double best = INFINITY;
                for (std::size_t i = 0; i < pts.size(); ++i)
                    for (std::size_t j = i + 1; j < pts.size(); ++j) {
                        double dx = std::abs(pts[i].x - pts[j].x);
                        if (periodic) dx = std::min(dx, Lx - dx);
                        const double dy = pts[i].y - pts[j].y;
                        best = std::min(best, std::sqrt(dx * dx + dy * dy));
                    }
                CHECK(hg::min_center_distance(pts, Lx, Ly, periodic) == best);
            }
        }
    }

    return report("obstacles_io");
}
