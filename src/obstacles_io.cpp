#include "obstacles_io.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <fstream>
#include <limits>
#include <numbers>
#include <set>
#include <sstream>
#include <stdexcept>

#include "sha256.hpp"
#include "text.hpp"

namespace hg {

std::string to_string(Boundary b) { return b == Boundary::PeriodicX ? "periodic_x" : "walls_x"; }

double Obstacles::spacing() const { return 1.0 / std::sqrt(rho_O); }

double Obstacles::free_gap() const { return spacing() - 2.0 * R - 1.0; }

std::optional<double> Obstacles::kappa() const {
    if (!K) return std::nullopt;
    return *K * spacing() / (2.0 * std::numbers::pi);
}

const std::string* Obstacles::get(const std::string& key) const {
    for (const auto& [k, v] : header)
        if (k == key) return &v;
    return nullptr;
}

double min_center_distance(const std::vector<Point>& pts, double Lx, double Ly, bool periodic_x) {
    const std::size_t n = pts.size();
    double best = std::numeric_limits<double>::infinity();
    if (n < 2) return best;

    const auto dist2 = [&](const Point& a, const Point& b) {
        double dx = std::abs(a.x - b.x);
        if (periodic_x) dx = std::min(dx, Lx - dx);
        const double dy = a.y - b.y;
        return dx * dx + dy * dy;
    };
    const auto brute_force = [&] {
        double b2 = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j) b2 = std::min(b2, dist2(pts[i], pts[j]));
        return std::sqrt(b2);
    };

    // Cells of side >= 1.5 a. The closest pair of any arrangement of this density is nearly always
    // closer than that (the densest packing gives 1.075 a), so the 3 x 3 neighbourhood finds it.
    // When it does not (very few points, or points pushed to the open y boundaries), the result is
    // not trusted and the O(N^2) search is used instead.
    const double h = 1.5 * std::sqrt(Lx * Ly / static_cast<double>(n));
    const int nx = std::max(1, static_cast<int>(Lx / h));
    const int ny = std::max(1, static_cast<int>(Ly / h));
    const double cx = Lx / nx, cy = Ly / ny;
    if (nx < 3 && ny < 3) return brute_force();

    const auto cell_of = [&](const Point& p) {
        const int i = std::clamp(static_cast<int>(p.x / cx), 0, nx - 1);
        const int j = std::clamp(static_cast<int>(p.y / cy), 0, ny - 1);
        return std::pair{i, j};
    };
    std::vector<std::vector<std::size_t>> cells(static_cast<std::size_t>(nx) * ny);
    for (std::size_t k = 0; k < n; ++k) {
        const auto [i, j] = cell_of(pts[k]);
        cells[static_cast<std::size_t>(j) * nx + i].push_back(k);
    }

    double best2 = std::numeric_limits<double>::infinity();
    std::vector<int> neigh;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            neigh.clear();
            for (int dj = -1; dj <= 1; ++dj) {
                const int jj = j + dj;
                if (jj < 0 || jj >= ny) continue;
                for (int di = -1; di <= 1; ++di) {
                    int ii = i + di;
                    if (periodic_x) ii = (ii + nx) % nx;
                    else if (ii < 0 || ii >= nx) continue;
                    neigh.push_back(jj * nx + ii);
                }
            }
            std::sort(neigh.begin(), neigh.end());
            neigh.erase(std::unique(neigh.begin(), neigh.end()), neigh.end());
            for (const std::size_t a : cells[static_cast<std::size_t>(j) * nx + i])
                for (const int c : neigh)
                    for (const std::size_t b : cells[static_cast<std::size_t>(c)])
                        if (b > a) best2 = std::min(best2, dist2(pts[a], pts[b]));
        }
    }
    best = std::sqrt(best2);
    if (!(best < std::min(cx, cy))) return brute_force();
    return best;
}

namespace {

[[noreturn]] void fail(const std::string& source, const std::string& what) {
    throw std::runtime_error(std::format("{}: invalid obstacle file: {}", source, what));
}

const std::set<std::string> k_required = {
    "format", "generator", "generator_version", "mode", "class", "Lx", "Ly", "boundary",
    "n_obstacles", "rho_O", "R", "d_min", "seed", "created", "sha256_body"};

}  // namespace

Obstacles parse_obstacles(const std::string& contents, const std::string& source) {
    Obstacles o;
    o.source = source;

    if (contents.find('\r') != std::string::npos) fail(source, "CR characters found: line endings must be LF");

    // Header: every line that starts with '#', up to the first one that does not.
    std::size_t pos = 0;
    int line_no = 0;
    while (pos < contents.size() && contents[pos] == '#') {
        ++line_no;
        const std::size_t eol = contents.find('\n', pos);
        if (eol == std::string::npos) fail(source, "the header is not terminated by a newline");
        const std::string_view line = std::string_view(contents).substr(pos + 1, eol - pos - 1);
        pos = eol + 1;
        const auto colon = line.find(':');
        if (colon == std::string_view::npos) continue;  // free comment line
        std::string key(trim(line.substr(0, colon)));
        std::string value(trim(line.substr(colon + 1)));
        if (o.get(key)) fail(source, std::format("header key '{}' repeated (line {})", key, line_no));
        o.header.emplace_back(std::move(key), std::move(value));
    }
    const std::string body = contents.substr(pos);
    const int body_first_line = line_no + 1;

    // Rule 1: format version and required keys.
    for (const auto& key : k_required)
        if (!o.get(key)) fail(source, std::format("required header key '{}' is missing", key));
    const auto text = [&](const char* key) { return *o.get(key); };
    const auto real = [&](const char* key) {
        const auto v = parse_double(text(key));
        if (!v) fail(source, std::format("header key '{}' is not a finite number: '{}'", key, text(key)));
        return *v;
    };
    const auto integer = [&](const char* key) {
        const auto v = parse_int(text(key));
        if (!v) fail(source, std::format("header key '{}' is not an integer: '{}'", key, text(key)));
        return *v;
    };

    o.format = static_cast<int>(integer("format"));
    if (o.format != 1) fail(source, std::format("format {} is not supported (this reader handles version 1)", o.format));
    o.generator = text("generator");
    o.generator_version = text("generator_version");
    o.created = text("created");
    o.mode = text("mode");
    if (o.mode != "lattice" && o.mode != "continuum")
        fail(source, std::format("mode must be 'lattice' or 'continuum', got '{}'", o.mode));
    o.cls = text("class");
    if (o.cls != "lattice" && o.cls != "perturbed" && o.cls != "stealthy" && o.cls != "rsa" && o.cls != "poisson" &&
        o.cls != "fluid")
        fail(source, std::format("unknown class '{}'", o.cls));
    o.Lx = real("Lx");
    o.Ly = real("Ly");
    if (!(o.Lx > 0.0) || !(o.Ly > 0.0)) fail(source, "Lx and Ly must be > 0");
    if (text("boundary") == "periodic_x") o.boundary = Boundary::PeriodicX;
    else if (text("boundary") == "walls_x") o.boundary = Boundary::WallsX;
    else fail(source, std::format("boundary must be 'periodic_x' or 'walls_x', got '{}'", text("boundary")));
    const long long n_declared = integer("n_obstacles");
    if (n_declared < 1) fail(source, "n_obstacles must be >= 1");
    o.rho_O = real("rho_O");
    o.R = real("R");
    o.d_min = real("d_min");
    {
        const auto s = parse_uint(text("seed"));
        if (!s) fail(source, std::format("seed is not a non-negative integer: '{}'", text("seed")));
        o.seed = *s;
    }
    o.sha256_body = text("sha256_body");

    if (const auto* c = o.get("columns"); c && *c != "x y")
        fail(source, std::format("columns '{}' not supported: this simulator requires a common radius "
                                 "and the two-column body 'x y'", *c));
    if (o.get("K")) o.K = real("K");
    if (o.get("n_constrained_modes")) o.n_constrained_modes = integer("n_constrained_modes");
    if (const auto* c = o.get("chi_convention")) {
        if (*c != "point_pattern" && *c != "binary_lattice")
            fail(source, std::format("chi_convention must be 'point_pattern' or 'binary_lattice', got '{}'", *c));
        o.chi_convention = *c;
    }
    if (o.get("chi")) {
        o.chi = real("chi");
        if (!o.chi_convention) fail(source, "chi is given without chi_convention");
    }
    if (o.cls == "stealthy") {
        if (!o.K) fail(source, "class stealthy requires K");
        if (!o.n_constrained_modes) fail(source, "class stealthy requires n_constrained_modes");
        if (!o.chi_convention) fail(source, "class stealthy requires chi_convention");
    }
    if (o.K && !o.n_constrained_modes) fail(source, "K is given without n_constrained_modes");
    if (o.get("lattice_constant")) o.lattice_constant = real("lattice_constant");
    if (o.mode == "lattice" && !o.lattice_constant) fail(source, "mode lattice requires lattice_constant");

    // Body: one "x y" record per line.
    {
        std::size_t p = 0;
        int ln = body_first_line;
        while (p < body.size()) {
            std::size_t eol = body.find('\n', p);
            if (eol == std::string::npos) eol = body.size();
            const std::string_view line = std::string_view(body).substr(p, eol - p);
            const auto sp = line.find_first_of(" \t");
            const auto rest = sp == std::string_view::npos ? std::string_view{} : trim(line.substr(sp));
            const auto x = sp == std::string_view::npos ? std::nullopt : parse_double(line.substr(0, sp));
            const auto y = parse_double(rest);
            if (!x || !y || rest.find_first_of(" \t") != std::string_view::npos)
                fail(source, std::format("line {}: expected a body record 'x y', got '{}'", ln, line));
            o.points.push_back({*x, *y});
            p = eol + 1;
            ++ln;
        }
    }

    // Rule 2: record count.
    const auto n = static_cast<long long>(o.points.size());
    if (n != n_declared) fail(source, std::format("n_obstacles is {} but the body has {} records", n_declared, n));

    // Rule 3: checksum of the body bytes, with no normalisation.
    const std::string digest = sha256_hex(body);
    if (digest != o.sha256_body)
        fail(source, std::format("sha256_body mismatch: header {}, body {}", o.sha256_body, digest));

    // Rule 4: declared density.
    const double rho = static_cast<double>(n) / (o.Lx * o.Ly);
    if (!(std::abs(rho - o.rho_O) < 1e-9))
        fail(source, std::format("rho_O is {} but N/(Lx Ly) = {} (difference {:.3e} >= 1e-9)",
                                 format_double(o.rho_O), format_double(rho), std::abs(rho - o.rho_O)));

    // Rule 5: positions inside the domain (they are not wrapped).
    for (std::size_t k = 0; k < o.points.size(); ++k) {
        const auto& q = o.points[k];
        if (!(q.x >= 0.0 && q.x < o.Lx && q.y >= 0.0 && q.y < o.Ly))
            fail(source, std::format("obstacle {} at ({}, {}) is outside [0, Lx) x [0, Ly)", k + 1,
                                     format_double(q.x), format_double(q.y)));
    }

    // Rules 6 and 7: radius, minimum distance under the declared boundary, overlaps.
    if (!(o.R > 0.0)) fail(source, "R must be > 0");
    if (o.points.size() >= 2) {
        const double measured = min_center_distance(o.points, o.Lx, o.Ly, o.boundary == Boundary::PeriodicX);
        if (!(std::abs(measured - o.d_min) <= 1e-6))
            fail(source, std::format("d_min is {} but the measured minimum distance ({}) is {}",
                                     format_double(o.d_min), to_string(o.boundary), format_double(measured)));
        if (measured < 2.0 * o.R)
            fail(source, std::format("obstacles overlap: minimum distance {} < 2R = {}",
                                     format_double(measured), format_double(2.0 * o.R)));
    }

    // Rule 8: lattice positions.
    if (o.mode == "lattice") {
        const double c = *o.lattice_constant;
        if (!(c > 0.0)) fail(source, "lattice_constant must be > 0");
        for (std::size_t k = 0; k < o.points.size(); ++k) {
            const auto& q = o.points[k];
            const double ex = std::abs(q.x - c * std::round(q.x / c));
            const double ey = std::abs(q.y - c * std::round(q.y / c));
            if (ex > 1e-9 || ey > 1e-9)
                fail(source, std::format("obstacle {} at ({}, {}) is not on the lattice of constant {}", k + 1,
                                         format_double(q.x), format_double(q.y), format_double(c)));
        }
    }

    if (o.free_gap() < 0.0)
        o.warnings.push_back(std::format(
            "free gap gamma = a - 2R - d = {:.4g} < 0: grains cannot pass between two obstacles at the mean "
            "spacing (extreme clogging regime)", o.free_gap()));
    return o;
}

Obstacles read_obstacles(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error(std::format("{}: cannot open the obstacle file", path));
    std::ostringstream ss;
    ss << in.rdbuf();
    return parse_obstacles(ss.str(), path);
}

}  // namespace hg
