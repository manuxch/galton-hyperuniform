#include "rsa.hpp"

#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "obstacles_io.hpp"
#include "random.hpp"
#include "sha256.hpp"
#include "text.hpp"

namespace hg {

namespace {

/// x reduced to [0, L), also after rounding to the written digits.
double wrap(double x, double L) {
    x -= L * std::floor(x / L);
    double w = *parse_double(format_double(x));
    if (w >= L) w -= L;
    if (w < 0) w = 0;
    return w;
}

}  // namespace

std::string random_sequential(const RsaSpec& s) {
    if (!(s.Lx > 0) || !(s.Ly > 0)) throw std::invalid_argument("rsa: Lx and Ly must be > 0");
    if (s.n < 2) throw std::invalid_argument("rsa: at least 2 obstacles");
    if (!(s.radius > 0)) throw std::invalid_argument("rsa: the radius must be > 0");
    const double D = s.exclusion > 0 ? s.exclusion : 2 * s.radius;
    if (D < 2 * s.radius * (1 - 1e-12)) throw std::invalid_argument("rsa: the exclusion distance must be >= 2R");
    const double phi = s.n * std::numbers::pi * D * D / 4 / (s.Lx * s.Ly);
    if (phi > 0.5)
        throw std::invalid_argument(std::format("rsa: covered fraction {} above 0.5 (RSA jams at 0.547)",
                                                format_double(phi)));
    const double Lx = *parse_double(format_double(s.Lx));
    const double Ly = *parse_double(format_double(s.Ly));

    // Cells of side >= D: a draw only needs the 3 x 3 neighbouring cells.
    const int cx = std::max(1, static_cast<int>(Lx / D));
    const int cy = std::max(1, static_cast<int>(Ly / D));
    std::vector<std::vector<int>> cell(static_cast<std::size_t>(cx) * cy);
    const auto cell_of = [&](const Point& p) {
        const int i = std::min(cx - 1, static_cast<int>(p.x / Lx * cx));
        const int j = std::min(cy - 1, static_cast<int>(p.y / Ly * cy));
        return std::pair{i, j};
    };
    std::vector<Point> pts;
    pts.reserve(static_cast<std::size_t>(s.n));
    const auto free = [&](const Point& q) {
        const auto [i, j] = cell_of(q);
        for (int di = -1; di <= 1; ++di)
            for (int dj = -1; dj <= 1; ++dj) {
                const int ii = ((i + di) % cx + cx) % cx, jj = ((j + dj) % cy + cy) % cy;
                for (const int k : cell[static_cast<std::size_t>(jj) * cx + ii]) {
                    double ddx = std::abs(pts[k].x - q.x), ddy = std::abs(pts[k].y - q.y);
                    ddx = std::min(ddx, Lx - ddx);
                    ddy = std::min(ddy, Ly - ddy);
                    if (ddx * ddx + ddy * ddy < D * D) return false;
                }
            }
        return true;
    };
    Rng rng(s.seed);
    long draws = 0;
    const long max_draws = 1000L * s.n;
    while (static_cast<int>(pts.size()) < s.n) {
        if (++draws > max_draws) throw std::runtime_error("rsa: no room after 1000 n draws");
        const Point q{wrap(rng.uniform(0, Lx), Lx), wrap(rng.uniform(0, Ly), Ly)};
        if (!free(q)) continue;
        const auto [i, j] = cell_of(q);
        cell[static_cast<std::size_t>(j) * cx + i].push_back(static_cast<int>(pts.size()));
        pts.push_back(q);
    }

    std::string body;
    for (const auto& p : pts) body += format_double(p.x) + ' ' + format_double(p.y) + '\n';
    std::string h;
    h += "# format: 1\n";
    h += "# generator: hyperGalton2D make_rsa\n";
    h += "# generator_version: " + s.generator_version + "\n";
    h += "# mode: continuum\n";
    h += "# class: rsa\n";
    h += "# Lx: " + format_double(Lx) + "\n";
    h += "# Ly: " + format_double(Ly) + "\n";
    h += "# boundary: periodic_x\n";
    h += std::format("# n_obstacles: {}\n", s.n);
    h += "# rho_O: " + format_double(s.n / (Lx * Ly)) + "\n";
    h += "# R: " + format_double(s.radius) + "\n";
    h += "# d_min: " + format_double(min_center_distance(pts, Lx, Ly, true)) + "\n";
    h += std::format("# seed: {}\n", s.seed);
    h += "# created: " + s.created + "\n";
    h += "# sha256_body: " + sha256_hex(body) + "\n";
    h += "# columns: x y\n";
    h += std::format("# notes: random sequential adsorption on the torus, exclusion distance {}, covered "
                     "fraction {}, {} draws{}{}\n",
                     format_double(D), format_double(phi), draws, s.notes.empty() ? "" : "; ", s.notes);
    std::string file = h + body;
    (void)parse_obstacles(file, "make_rsa output");
    return file;
}

}  // namespace hg
