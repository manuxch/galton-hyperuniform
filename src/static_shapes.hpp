/// \file static_shapes.hpp
/// \brief Reader and validator of the static-shapes file, version 1: extra fixed shapes (circles, capsules, convex polygons)
/// for walls, hoppers and dividers, optional and off by default. Specification: examples/static-shapes-format.md.
///
/// The obstacle format (obstacles_io.hpp) is a list of equal circles; this file is separate. Its
/// coordinates are in the frame of the obstacle file (x in [0, Lx], y up, the same origin as the pins); the simulator
/// adds the bottom of the obstacle band to y, as it does for the pins.
///
/// The reader checks, rather than trusts, what the header declares, and throws std::runtime_error with the file name and an
/// explicit message when one of these rules fails:
///   1. `format: 1`, `kind: static_shapes` and every required key present;
///   2. no CR characters; the number of body records equal to `n_shapes`;
///   3. recomputed `sha256_body` equal to the header (the digest covers the body only, not the header keys);
///   4. every record well formed: known kind and tag (`wall` or `gate`), finite numbers, radii and lengths above the Box2D
///      linear slop floor, polygons with 3 to 8 vertices (an integer count), counter-clockwise, strictly convex and simple (total turning of one
///      turn: a pentagram is rejected), with edges not shorter than that floor;
///   5. `bin_edges` strictly increasing inside (0, Lx), and `count_line_y` only together with them.
/// Against an obstacle file (check_against_obstacles): `Lx` equal to the obstacle file's, no shape overlaps a pin.
/// Against the world (Board, DiluteRun): shapes inside the box, `count_line_y` between the absorbing line and the injection height,
/// gate / `hopper_fill` and `bins_file` rules. `hyperGalton2D --check` applies all of them by building the run and discarding it.

#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "obstacles_io.hpp"

namespace hg {

struct Shape {
    enum class Kind { Circle, Capsule, Polygon };
    Kind kind = Kind::Circle;
    bool gate = false;       ///< Tag `gate`: exists only until the hopper is released (params: hopper_fill)
    std::vector<Point> pts;  ///< Circle: centre; capsule: the two centres; polygon: vertices, counter-clockwise
    double r = 0.0;          ///< Circle and capsule radius (0 for a polygon)
};

struct StaticShapes {
    std::string source;
    std::vector<std::pair<std::string, std::string>> header;   ///< Header keys in file order
    int format = 0;
    std::string generator, generator_version, created;
    double Lx = 0.0;
    std::string sha256_body;             ///< As declared (and verified)
    std::vector<Shape> shapes;           ///< Body, in file order
    /// Bins (optional): interior edges, strictly increasing in (0, Lx). Bin i is [edge[i-1], edge[i]) with edge[-1] = -inf and
    /// edge[n-1] = +inf, so there are bin_edges.size() + 1 bins.
    std::vector<double> bin_edges;
    /// Height of the counting line, in the frame of the file (a grain crossing it downwards enters a bin).
    std::optional<double> count_line_y;

    [[nodiscard]] const std::string* get(const std::string& key) const;
    [[nodiscard]] int n_gate() const;
    [[nodiscard]] int n_bins() const { return bin_edges.empty() ? 0 : static_cast<int>(bin_edges.size()) + 1; }
    /// Bin of abscissa x (0-based); -1 without bins.
    [[nodiscard]] int bin_of(double x) const;
};

/// Reads and validates a static-shapes file. Throws std::runtime_error on any violation.
[[nodiscard]] StaticShapes read_static_shapes(const std::string& path);
/// Same, from the file contents in memory; `source` is used in messages only.
[[nodiscard]] StaticShapes parse_static_shapes(const std::string& contents, const std::string& source);

/// Signed distance from the point (x, y) to the shape (negative inside it).
[[nodiscard]] double shape_distance(const Shape& s, double x, double y);
/// Bounding box {xmin, ymin, xmax, ymax}.
struct Box {
    double xmin, ymin, xmax, ymax;
};
[[nodiscard]] Box shape_bounds(const Shape& s);

/// Checks a set of shapes against the obstacle file: same Lx, no pin overlapped by a shape. Throws std::runtime_error.
void check_against_obstacles(const StaticShapes& shapes, const Obstacles& obs);

}  // namespace hg
