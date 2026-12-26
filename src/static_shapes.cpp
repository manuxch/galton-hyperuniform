#include "static_shapes.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <numbers>
#include <set>
#include <sstream>
#include <stdexcept>

#include "sha256.hpp"
#include "text.hpp"

namespace hg {

namespace {

constexpr double k_min_size = 0.01;      ///< Floor for radii, capsule lengths and polygon edges (Box2D linear slop is 0.005 at 1 unit per metre)
constexpr double k_max_coord = 1e4;
constexpr std::size_t k_max_vertices = 8;   // B2_MAX_POLYGON_VERTICES

[[noreturn]] void fail(const std::string& source, const std::string& what) {
    throw std::runtime_error(std::format("{}: invalid static-shapes file: {}", source, what));
}

const std::set<std::string> k_required = {"format", "kind", "generator", "generator_version", "created", "Lx", "n_shapes", "sha256_body"};

double segment_distance(const Point& a, const Point& b, double x, double y) {
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double len2 = dx * dx + dy * dy;
    double t = len2 > 0.0 ? ((x - a.x) * dx + (y - a.y) * dy) / len2 : 0.0;
    t = std::clamp(t, 0.0, 1.0);
    return std::hypot(x - (a.x + t * dx), y - (a.y + t * dy));
}

}  // namespace

const std::string* StaticShapes::get(const std::string& key) const {
    for (const auto& [k, v] : header)
        if (k == key) return &v;
    return nullptr;
}

int StaticShapes::n_gate() const {
    int n = 0;
    for (const auto& s : shapes) n += s.gate ? 1 : 0;
    return n;
}

int StaticShapes::bin_of(double x) const {
    if (bin_edges.empty()) return -1;
    return static_cast<int>(std::upper_bound(bin_edges.begin(), bin_edges.end(), x) - bin_edges.begin());
}

double shape_distance(const Shape& s, double x, double y) {
    switch (s.kind) {
        case Shape::Kind::Circle: return std::hypot(x - s.pts[0].x, y - s.pts[0].y) - s.r;
        case Shape::Kind::Capsule: return segment_distance(s.pts[0], s.pts[1], x, y) - s.r;
        case Shape::Kind::Polygon: {
            double d = 1e300;
            bool inside = true;
            const std::size_t n = s.pts.size();
            for (std::size_t i = 0; i < n; ++i) {
                const Point& a = s.pts[i];
                const Point& b = s.pts[(i + 1) % n];
                d = std::min(d, segment_distance(a, b, x, y));
                if ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x) < 0.0) inside = false;   // counter-clockwise: inside is on the left
            }
            return inside ? -d : d;
        }
    }
    return 0.0;
}

Box shape_bounds(const Shape& s) {
    Box b{1e300, 1e300, -1e300, -1e300};
    for (const auto& p : s.pts) {
        b.xmin = std::min(b.xmin, p.x - s.r);
        b.ymin = std::min(b.ymin, p.y - s.r);
        b.xmax = std::max(b.xmax, p.x + s.r);
        b.ymax = std::max(b.ymax, p.y + s.r);
    }
    return b;
}

StaticShapes parse_static_shapes(const std::string& contents, const std::string& source) {
    StaticShapes o;
    o.source = source;
    if (contents.find('\r') != std::string::npos) fail(source, "CR characters found: line endings must be LF");

    std::size_t pos = 0;
    int line_no = 0;
    while (pos < contents.size() && contents[pos] == '#') {
        ++line_no;
        const std::size_t eol = contents.find('\n', pos);
        if (eol == std::string::npos) fail(source, "the header is not terminated by a newline");
        const std::string_view line = std::string_view(contents).substr(pos + 1, eol - pos - 1);
        pos = eol + 1;
        const auto colon = line.find(':');
        if (colon == std::string_view::npos) continue;
        std::string key(trim(line.substr(0, colon)));
        std::string value(trim(line.substr(colon + 1)));
        if (o.get(key)) fail(source, std::format("header key '{}' repeated (line {})", key, line_no));
        o.header.emplace_back(std::move(key), std::move(value));
    }
    const std::string body = contents.substr(pos);
    const int body_first_line = line_no + 1;

    // Rule 1.
    for (const auto& key : k_required)
        if (!o.get(key)) fail(source, std::format("required header key '{}' is missing", key));
    const auto text = [&](const char* key) { return *o.get(key); };
    const auto real = [&](const std::string& what, const std::string& v) {
        const auto x = parse_double(v);
        if (!x) fail(source, std::format("{} is not a finite number: '{}'", what, v));
        return *x;
    };
    {
        const auto f = parse_int(text("format"));
        if (!f) fail(source, std::format("header key 'format' is not an integer: '{}'", text("format")));
        o.format = static_cast<int>(*f);
    }
    if (o.format != 1) fail(source, std::format("format {} is not supported (this reader handles version 1)", o.format));
    if (text("kind") != "static_shapes") fail(source, std::format("kind must be 'static_shapes', got '{}'", text("kind")));
    o.generator = text("generator");
    o.generator_version = text("generator_version");
    o.created = text("created");
    o.Lx = real("Lx", text("Lx"));
    if (!(o.Lx > 0.0)) fail(source, "Lx must be > 0");
    o.sha256_body = text("sha256_body");
    const auto n_declared = parse_int(text("n_shapes"));
    if (!n_declared || *n_declared < 0) fail(source, std::format("n_shapes is not a non-negative integer: '{}'", text("n_shapes")));

    // Rule 5 (header part).
    if (const std::string* e = o.get("bin_edges")) {
        std::istringstream ss(*e);
        std::string tok;
        while (ss >> tok) o.bin_edges.push_back(real("bin_edges entry", tok));
        if (o.bin_edges.empty()) fail(source, "bin_edges is empty");
        for (std::size_t i = 0; i < o.bin_edges.size(); ++i) {
            if (!(o.bin_edges[i] > 0.0 && o.bin_edges[i] < o.Lx)) fail(source, std::format("bin edge {} is outside (0, Lx = {})", format_double(o.bin_edges[i]), format_double(o.Lx)));
            if (i > 0 && !(o.bin_edges[i] > o.bin_edges[i - 1])) fail(source, "bin_edges must be strictly increasing");
        }
    }
    if (const std::string* c = o.get("count_line_y")) {
        if (o.bin_edges.empty()) fail(source, "count_line_y is given without bin_edges");
        o.count_line_y = real("count_line_y", *c);
    } else if (!o.bin_edges.empty()) {
        fail(source, "bin_edges is given without count_line_y");
    }

    // Body.
    {
        std::size_t p = 0;
        int ln = body_first_line;
        while (p < body.size()) {
            std::size_t eol = body.find('\n', p);
            if (eol == std::string::npos) eol = body.size();
            const std::string line(body, p, eol - p);
            p = eol + 1;
            const int this_line = ln++;
            std::istringstream ss(line);
            std::vector<std::string> tok;
            for (std::string t; ss >> t;) tok.push_back(t);
            if (tok.empty()) fail(source, std::format("line {}: blank line in the body", this_line));
            const auto bad = [&](const std::string& what) { fail(source, std::format("line {}: {}", this_line, what)); };
            Shape s;
            if (tok.size() < 2) bad("expected 'kind tag numbers...'");
            if (tok[1] == "wall") s.gate = false;
            else if (tok[1] == "gate") s.gate = true;
            else bad(std::format("unknown tag '{}' (expected 'wall' or 'gate')", tok[1]));
            std::vector<double> v;
            for (std::size_t i = 2; i < tok.size(); ++i) {
                const auto x = parse_double(tok[i]);
                if (!x) bad(std::format("'{}' is not a finite number", tok[i]));
                if (std::abs(*x) > k_max_coord) bad(std::format("|{}| exceeds {}", tok[i], k_max_coord));
                v.push_back(*x);
            }
            if (tok[0] == "circle") {
                s.kind = Shape::Kind::Circle;
                if (v.size() != 3) bad("circle needs 'x y r'");
                s.pts = {{v[0], v[1]}};
                s.r = v[2];
                if (!(s.r >= k_min_size)) bad(std::format("radius {} is below {}", format_double(s.r), k_min_size));
            } else if (tok[0] == "capsule") {
                s.kind = Shape::Kind::Capsule;
                if (v.size() != 5) bad("capsule needs 'x1 y1 x2 y2 r'");
                s.pts = {{v[0], v[1]}, {v[2], v[3]}};
                s.r = v[4];
                if (!(s.r >= k_min_size)) bad(std::format("radius {} is below {}", format_double(s.r), k_min_size));
                if (!(std::hypot(v[0] - v[2], v[1] - v[3]) >= k_min_size)) bad(std::format("the capsule centres are closer than {}", k_min_size));
            } else if (tok[0] == "polygon") {
                s.kind = Shape::Kind::Polygon;
                if (v.empty()) bad("polygon needs 'n x1 y1 ... xn yn'");
                const double nd = v[0];
                if (nd != std::floor(nd) || nd < 3.0 || nd > static_cast<double>(k_max_vertices))
                    bad(std::format("polygon vertex count {} must be an integer in [3, {}]", format_double(nd), k_max_vertices));
                const auto n = static_cast<std::size_t>(nd);
                if (v.size() != 1 + 2 * n) bad(std::format("polygon declares {} vertices but gives {} numbers", n, v.size() - 1));
                for (std::size_t i = 0; i < n; ++i) s.pts.push_back({v[1 + 2 * i], v[2 + 2 * i]});
                double turning = 0.0;  // sum of the exterior angles: 2 pi for a simple convex polygon, 4 pi for a pentagram
                for (std::size_t i = 0; i < n; ++i) {
                    const Point& a = s.pts[i];
                    const Point& b = s.pts[(i + 1) % n];
                    const Point& c = s.pts[(i + 2) % n];
                    if (!(std::hypot(b.x - a.x, b.y - a.y) >= k_min_size)) bad(std::format("polygon edge {} is shorter than {}", i, k_min_size));
                    const double cross = (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x);
                    if (!(cross > 1e-9)) bad(std::format("polygon is not strictly convex and counter-clockwise at vertex {}", (i + 1) % n));
                    const double dot = (b.x - a.x) * (c.x - b.x) + (b.y - a.y) * (c.y - b.y);
                    turning += std::atan2(cross, dot);
                }
                if (std::abs(turning - 2.0 * std::numbers::pi) > 1e-6)
                    bad(std::format("polygon turns {} turns in total, not one: it is self-intersecting (star-shaped or winds more than once)",
                                    format_double(turning / (2.0 * std::numbers::pi))));
            } else {
                bad(std::format("unknown kind '{}' (expected circle, capsule or polygon)", tok[0]));
            }
            o.shapes.push_back(std::move(s));
        }
    }

    // Rules 2 and 3.
    if (static_cast<long long>(o.shapes.size()) != *n_declared)
        fail(source, std::format("n_shapes is {} but the body has {} records", *n_declared, o.shapes.size()));
    const std::string digest = sha256_hex(body);
    if (digest != o.sha256_body) fail(source, std::format("sha256_body mismatch: header {}, body {}", o.sha256_body, digest));
    return o;
}

StaticShapes read_static_shapes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error(std::format("{}: cannot open the static-shapes file", path));
    std::ostringstream ss;
    ss << in.rdbuf();
    return parse_static_shapes(ss.str(), path);
}

void check_against_obstacles(const StaticShapes& shapes, const Obstacles& obs) {
    if (std::abs(shapes.Lx - obs.Lx) > 1e-9)
        throw std::runtime_error(std::format("{}: Lx = {} differs from the obstacle file's Lx = {}", shapes.source,
                                             format_double(shapes.Lx), format_double(obs.Lx)));
    if (obs.boundary != Boundary::WallsX)
        throw std::runtime_error(std::format("{}: static shapes need the obstacle file's boundary walls_x (got {})", shapes.source, to_string(obs.boundary)));
    for (std::size_t k = 0; k < obs.points.size(); ++k)
        for (std::size_t i = 0; i < shapes.shapes.size(); ++i)
            if (shape_distance(shapes.shapes[i], obs.points[k].x, obs.points[k].y) < obs.R - 1e-9)
                throw std::runtime_error(std::format("{}: shape {} overlaps obstacle {} (distance from its centre {} < R = {})", shapes.source, i + 1, k + 1,
                                                     format_double(shape_distance(shapes.shapes[i], obs.points[k].x, obs.points[k].y)), format_double(obs.R)));
}

}  // namespace hg
