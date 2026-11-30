#include "lattice.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "obstacles_io.hpp"
#include "random.hpp"
#include "sha256.hpp"
#include "text.hpp"

namespace hg {

namespace {

std::string g9(double v) { return std::format("{:.9g}", v); }

/// The value as written in the file (nine significant digits, read back).
double written(double v) { return *parse_double(g9(v)); }

/// Standard normal deviate (Box-Muller on the portable uniforms of Rng).
double normal(Rng& rng) {
    const double u = 1.0 - rng.uniform();  // (0, 1]
    const double v = rng.uniform();
    return std::sqrt(-2.0 * std::log(u)) * std::cos(2.0 * std::numbers::pi * v);
}

/// x reduced to [0, L), also after rounding to the written digits.
double wrap(double x, double L) {
    x -= L * std::floor(x / L);
    double w = *parse_double(format_double(x));
    if (w >= L) w -= L;
    if (w < 0) w = 0;
    return w;
}

std::string perturbed(const LatticeSpec& s) {
    if (!s.periodic_x) throw std::invalid_argument("perturbed lattice: needs periodic_x (it lives on the torus)");
    if (s.rows % 2 != 0) throw std::invalid_argument("perturbed lattice: the number of rows must be even (torus)");
    if (!(s.perturbation_size > 0)) throw std::invalid_argument("perturbed lattice: the displacement size must be > 0");
    const bool disk = s.perturbation == Perturbation::Disk;
    if (disk && !(s.perturbation_size < (s.spacing - 2 * s.radius) / 2))
        throw std::invalid_argument(std::format("perturbed lattice: the disk radius must be < (a - 2R) / 2 = {}",
                                                format_double((s.spacing - 2 * s.radius) / 2)));
    const double dy = s.spacing * std::sqrt(3.0) / 2.0;
    const double Lx = written(s.columns * s.spacing);
    const double Ly = written(s.rows * dy);
    Rng rng(s.seed);
    std::vector<Point> pts;
    long redraws = 0;
    const auto overlaps = [&](const Point& q) {
        for (const auto& p : pts) {
            double ddx = std::abs(p.x - q.x), ddy = std::abs(p.y - q.y);
            ddx = std::min(ddx, Lx - ddx);
            ddy = std::min(ddy, Ly - ddy);
            if (ddx * ddx + ddy * ddy < 4 * s.radius * s.radius) return true;
        }
        return false;
    };
    for (int j = 0; j < s.rows; ++j)
        for (int i = 0; i < s.columns; ++i) {
            const double x0 = (i + 0.5 * (j % 2)) * s.spacing;
            const double y0 = j * dy;
            for (int attempt = 0;; ++attempt) {
                if (attempt > 1000) throw std::runtime_error("perturbed lattice: no room after 1000 draws; reduce sigma");
                double ux, uy;
                if (disk) {
                    const double r = s.perturbation_size * std::sqrt(rng.uniform());
                    const double t = 2.0 * std::numbers::pi * rng.uniform();
                    ux = r * std::cos(t), uy = r * std::sin(t);
                } else {
                    ux = s.perturbation_size * normal(rng), uy = s.perturbation_size * normal(rng);
                }
                const Point q{wrap(x0 + ux, Lx), wrap(y0 + uy, Ly)};
                if (!disk && overlaps(q)) {
                    ++redraws;
                    continue;
                }
                pts.push_back(q);
                break;
            }
        }
    std::string body;
    for (const auto& p : pts) body += format_double(p.x) + ' ' + format_double(p.y) + '\n';
    const int n = s.rows * s.columns;
    const double sd = disk ? s.perturbation_size / 2 : s.perturbation_size;
    std::string h;
    h += "# format: 1\n";
    h += "# generator: hyperGalton2D make_lattice\n";
    h += "# generator_version: " + s.generator_version + "\n";
    h += "# mode: continuum\n";
    h += "# class: perturbed\n";
    h += "# Lx: " + g9(Lx) + "\n";
    h += "# Ly: " + g9(Ly) + "\n";
    h += "# boundary: periodic_x\n";
    h += std::format("# n_obstacles: {}\n", n);
    h += "# rho_O: " + format_double(n / (Lx * Ly)) + "\n";
    h += "# R: " + format_double(s.radius) + "\n";
    h += "# d_min: " + format_double(min_center_distance(pts, Lx, Ly, true)) + "\n";
    h += std::format("# seed: {}\n", s.seed);
    h += "# created: " + s.created + "\n";
    h += "# sha256_body: " + sha256_hex(body) + "\n";
    h += "# sigma_perturbation: " + format_double(sd) + "\n";
    h += "# columns: x y\n";
    h += std::format("# notes: perturbed triangular lattice, a = {}, {} x {} (columns x rows) on the torus, "
                     "independent displacements {}{}{}\n",
                     format_double(s.spacing), s.columns, s.rows,
                     disk ? std::format("uniform in a disk of radius {}", format_double(s.perturbation_size))
                          : std::format("Gaussian, sd {} per component, {} redraws to avoid overlaps",
                                        format_double(s.perturbation_size), redraws),
                     s.notes.empty() ? "" : "; ", s.notes);
    std::string file = h + body;
    (void)parse_obstacles(file, "make_lattice output");
    return file;
}

}  // namespace

std::string triangular_lattice(const LatticeSpec& s) {
    if (!(s.radius > 0)) throw std::invalid_argument("lattice: the radius must be > 0");
    if (!(s.spacing > 2 * s.radius)) throw std::invalid_argument("lattice: the spacing must exceed 2R");
    if (s.columns < 2 || s.rows < 1) throw std::invalid_argument("lattice: at least 2 columns and 1 row");
    if (s.perturbation != Perturbation::None) {
        if (s.row_shift || s.row_spacing != 0.0) throw std::invalid_argument("lattice: a perturbed lattice cannot be sheared");
        return perturbed(s);
    }
    if (s.row_spacing < 0.0) throw std::invalid_argument("lattice: the row spacing must be > 0");
    if (s.row_spacing != 0.0 && !(s.row_spacing >= s.spacing * std::sqrt(3.0) / 2.0 * (1.0 - 1e-12)))
        throw std::invalid_argument("lattice: the row spacing must be at least a sqrt(3)/2 (so that only adjacent rows are neighbours)");
    if (s.row_shift && !(*s.row_shift >= 0.0 && *s.row_shift < 1.0))
        throw std::invalid_argument("lattice: the row shift must be in [0, 1)");

    const double dy = s.row_spacing > 0.0 ? s.row_spacing : s.spacing * std::sqrt(3.0) / 2.0;
    const double Lx = written(s.columns * s.spacing);
    const double Ly = written(s.rows * dy);

    std::string body;
    std::vector<Point> pts;
    pts.reserve(static_cast<std::size_t>(s.rows) * static_cast<std::size_t>(s.columns));
    for (int j = 0; j < s.rows; ++j)
        for (int i = 0; i < s.columns; ++i) {
            double x = (i + 0.5 * (j % 2)) * s.spacing;
            if (s.row_shift) {
                const double c = std::fmod(i + *s.row_shift * j, static_cast<double>(s.columns));
                x = c * s.spacing;
            }
            const double y = j * dy;
            body += g9(x) + ' ' + g9(y) + '\n';
            pts.push_back({written(x), written(y)});
        }

    // Minimum distance on the written coordinates, minimum image in x when periodic. Only the
    // same and the adjacent rows can hold the nearest neighbour.
    double dmin = std::numeric_limits<double>::infinity();
    const auto at = [&](int j, int i) { return pts[static_cast<std::size_t>(j) * s.columns + i]; };
    for (int j = 0; j < s.rows; ++j)
        for (int i = 0; i < s.columns; ++i)
            for (int jj = j; jj <= j + 1 && jj < s.rows; ++jj)
                for (int ii = 0; ii < s.columns; ++ii) {
                    if (jj == j && ii <= i) continue;
                    double ddx = std::abs(at(jj, ii).x - at(j, i).x);
                    if (s.periodic_x) ddx = std::min(ddx, Lx - ddx);
                    const double ddy = at(jj, ii).y - at(j, i).y;
                    dmin = std::min(dmin, std::hypot(ddx, ddy));
                }

    const int n = s.rows * s.columns;
    std::string h;
    h += "# format: 1\n";
    h += "# generator: hyperGalton2D make_lattice\n";
    h += "# generator_version: " + s.generator_version + "\n";
    h += "# mode: continuum\n";
    h += "# class: lattice\n";
    h += "# Lx: " + g9(Lx) + "\n";
    h += "# Ly: " + g9(Ly) + "\n";
    h += std::string("# boundary: ") + (s.periodic_x ? "periodic_x" : "walls_x") + "\n";
    h += std::format("# n_obstacles: {}\n", n);
    h += "# rho_O: " + format_double(n / (Lx * Ly)) + "\n";
    h += "# R: " + format_double(s.radius) + "\n";
    h += "# d_min: " + format_double(dmin) + "\n";
    h += "# seed: 0\n";
    h += "# created: " + s.created + "\n";
    h += "# sha256_body: " + sha256_hex(body) + "\n";
    h += "# columns: x y\n";
    const std::string shear = s.row_shift || s.row_spacing > 0.0
        ? std::format(", sheared: row shift {} a per row, row spacing {}", format_double(s.row_shift.value_or(0.5)),
                      format_double(dy)) : std::string();
    h += std::format("# notes: {} lattice, a = {}, {} x {} (columns x rows), rows horizontal{}{}{}\n",
                     shear.empty() ? "triangular" : "row-shifted", format_double(s.spacing), s.columns, s.rows, shear,
                     s.notes.empty() ? "" : "; ", s.notes);

    std::string file = h + body;
    (void)parse_obstacles(file, "make_lattice output");  // the format's own reader must accept it
    return file;
}

}  // namespace hg
