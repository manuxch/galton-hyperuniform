// Triangular lattice generator (lattice.hpp): reproduces the body of the format example byte for
// byte, writes a file the strict reader accepts, and rejects impossible lattices; perturbed
// lattices (bounded and Gaussian displacements on the torus).
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "check.hpp"
#include "lattice.hpp"
#include "obstacles_io.hpp"

namespace {

std::string body_of(const std::string& file) {
    std::size_t pos = 0;
    while (pos < file.size() && file[pos] == '#') pos = file.find('\n', pos) + 1;
    return file.substr(pos);
}

hg::LatticeSpec spec(double a, double R, int nx, int ny) {
    hg::LatticeSpec s;
    s.spacing = a, s.radius = R, s.columns = nx, s.rows = ny;
    s.created = "2026-10-26";
    s.generator_version = "test";
    return s;
}

void test_format_example(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    const std::string example = ss.str();
    const std::string file = hg::triangular_lattice(spec(2, 0.2, 8, 8));
    CHECK(body_of(file) == body_of(example));
    const auto o = hg::parse_obstacles(file, "lattice");
    const auto e = hg::parse_obstacles(example, "example");
    CHECK(o.sha256_body == e.sha256_body);
    CHECK(o.Lx == e.Lx && o.Ly == e.Ly && o.rho_O == e.rho_O);
    CHECK(std::abs(o.d_min - 2) < 1e-7);
}

void test_bruno_geometry() {
    // Bruno et al. (2003), L = 5.4 cm, d = 1 cm: a = 5.4 d, R = 0.2 d, 45 rows.
    const auto o = hg::parse_obstacles(hg::triangular_lattice(spec(5.4, 0.2, 10, 45)), "bruno");
    CHECK(o.points.size() == 450u);
    CHECK(std::abs(o.d_min - 5.4) < 1e-6);
    CHECK(std::abs(o.Ly - 45 * 5.4 * std::sqrt(3.0) / 2) < 1e-6);
    CHECK(o.boundary == hg::Boundary::PeriodicX);
    // walls_x: the minimum distance is measured without the image across the edge
    auto w = spec(5.4, 0.2, 2, 1);
    w.periodic_x = false;
    CHECK(hg::parse_obstacles(hg::triangular_lattice(w), "walls").boundary == hg::Boundary::WallsX);
}

void test_rejects() {
    bool thrown = false;
    try {
        (void)hg::triangular_lattice(spec(0.4, 0.2, 4, 4));
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    CHECK(thrown);
    thrown = false;
    try {
        (void)hg::triangular_lattice(spec(2, 0.2, 1, 4));
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    CHECK(thrown);
}

bool throws(const hg::LatticeSpec& s) {
    try {
        (void)hg::triangular_lattice(s);
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

/// Perturbed lattice: every point within D of its node (on the torus), the strict reader accepts
/// it, the same seed gives the same file and another seed another one, and the impossible cases
/// are rejected.
void test_perturbed() {
    auto s = spec(2.4, 0.2, 20, 12);
    s.perturbation = hg::Perturbation::Disk;
    s.perturbation_size = 0.8;
    s.seed = 7;
    const std::string file = hg::triangular_lattice(s);
    const auto o = hg::parse_obstacles(file, "perturbed");
    CHECK(o.cls == "perturbed" && o.seed == 7 && o.points.size() == 240);
    CHECK(file.find("# sigma_perturbation: 0.4\n") != std::string::npos);  // D / 2 per component
    const double dy = 2.4 * std::sqrt(3.0) / 2.0;
    double max_u = 0, mean_ux = 0, mean_u2 = 0;
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 20; ++i) {
            const auto& p = o.points[static_cast<std::size_t>(j * 20 + i)];
            double ux = p.x - (i + 0.5 * (j % 2)) * 2.4, uy = p.y - j * dy;
            ux -= o.Lx * std::round(ux / o.Lx);
            uy -= o.Ly * std::round(uy / o.Ly);
            max_u = std::max(max_u, std::hypot(ux, uy));
            mean_ux += ux / 240;
            mean_u2 += (ux * ux + uy * uy) / 240;
        }
    CHECK(max_u <= 0.8 + 1e-9);
    CHECK(std::abs(mean_ux) < 0.1);
    CHECK(std::abs(mean_u2 - 0.32) < 0.06);  // <|u|^2> = D^2 / 2 for a uniform disk
    CHECK(o.d_min >= 2.4 - 2 * 0.8 - 1e-9);
    CHECK(hg::triangular_lattice(s) == file);
    auto s2 = s;
    s2.seed = 8;
    CHECK(hg::parse_obstacles(hg::triangular_lattice(s2), "seed 8").sha256_body != o.sha256_body);

    auto g = s;
    g.perturbation = hg::Perturbation::Gaussian;
    g.perturbation_size = 0.6;
    const auto og = hg::parse_obstacles(hg::triangular_lattice(g), "gaussian");
    CHECK(og.d_min >= 0.4);  // overlapping draws are redrawn
    CHECK(og.cls == "perturbed");

    auto big = s;
    big.perturbation_size = 1.0;  // = (a - 2R) / 2: two obstacles could overlap
    CHECK(throws(big));
    auto odd = s;
    odd.rows = 11;
    CHECK(throws(odd));
    auto walls = s;
    walls.periodic_x = false;
    CHECK(throws(walls));
}

void test_sheared() {
    // Square array, rows a apart, each shifted by epsilon a: the array of deterministic lateral displacement.
    auto s = spec(2.0, 0.2, 10, 8);
    s.row_spacing = 2.0;
    s.row_shift = 0.25;
    const auto o = hg::parse_obstacles(hg::triangular_lattice(s), "sheared");
    CHECK(o.points.size() == 80u);
    CHECK(std::abs(o.d_min - 2.0) < 1e-6);
    CHECK(std::abs(o.Ly - 16.0) < 1e-6);
    CHECK(std::abs(o.rho_O - 80.0 / (20.0 * 16.0)) < 1e-9);
    // row j = 2 starts at x = 0.5 a = 1; row 4 returns to 1 a = 2 (mod Lx the shift wraps)
    CHECK(std::abs(o.points[2 * 10].x - 1.0) < 1e-6);
    CHECK(std::abs(o.points[4 * 10].x - 2.0) < 1e-6);
    CHECK(std::abs(o.points[2 * 10].y - 4.0) < 1e-6);
    // shift 0.5 at the triangular row spacing is the triangular lattice (the same points, in another order)
    auto t = spec(2.0, 0.2, 8, 8);
    t.row_shift = 0.5;
    const auto tri = hg::parse_obstacles(hg::triangular_lattice(t), "tri");
    const auto base = hg::parse_obstacles(hg::triangular_lattice(spec(2.0, 0.2, 8, 8)), "base");
    CHECK(std::abs(tri.d_min - base.d_min) < 1e-9 && std::abs(tri.Ly - base.Ly) < 1e-9 && tri.points.size() == base.points.size());
    auto key = [](const hg::Obstacles& obs) {
        std::vector<std::pair<double, double>> v;
        for (const auto& q : obs.points) v.emplace_back(std::round(q.y * 1e6), std::round(q.x * 1e6));
        std::sort(v.begin(), v.end());
        return v;
    };
    CHECK(key(tri) == key(base));
    // rejects
    auto bad = spec(2.0, 0.2, 8, 8);
    bad.row_spacing = 1.0;
    bool th = false;
    try { (void)hg::triangular_lattice(bad); } catch (const std::invalid_argument&) { th = true; }
    CHECK(th);
    bad = spec(2.0, 0.2, 8, 8);
    bad.row_shift = 1.0;
    th = false;
    try { (void)hg::triangular_lattice(bad); } catch (const std::invalid_argument&) { th = true; }
    CHECK(th);
    bad = spec(2.0, 0.2, 8, 8);
    bad.perturbation = hg::Perturbation::Disk;
    bad.perturbation_size = 0.1;
    bad.row_shift = 0.1;
    th = false;
    try { (void)hg::triangular_lattice(bad); } catch (const std::invalid_argument&) { th = true; }
    CHECK(th);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    test_format_example(argv[1]);
    test_bruno_geometry();
    test_rejects();
    test_perturbed();
    test_sheared();
    return g_failures == 0 ? 0 : 1;
}
