/// \file obstacles_io.hpp
/// \brief Reader and validator of the obstacle file format, version 1.
///
/// Specification: the header and body of the format are described in README.md. The reader checks, rather than trusts, every
/// property the header declares, and throws std::runtime_error with an explicit message when one of
/// the eight rules of the specification fails:
///   1. supported `format` and every required key present (plus the stealthy diagnostics);
///   2. number of body records equal to `n_obstacles`;
///   3. recomputed `sha256_body` equal to the header;
///   4. |N/(Lx Ly) - rho_O| < 1e-9;
///   5. every coordinate inside [0, Lx) x [0, Ly);
///   6. R > 0 and measured minimum distance equal to `d_min` within 1e-6, under the declared
///      boundary (minimum image in x for periodic_x);
///   7. no overlap: measured minimum distance >= 2R;
///   8. for `mode: lattice`, coordinates are multiples of `lattice_constant` within 1e-9.
/// A negative free gap gamma = (rho_O^(-1/2) - 2R - 1) is reported as a warning, not an error.

#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace hg {

struct Point {
    double x = 0.0;
    double y = 0.0;
};

enum class Boundary {
    PeriodicX,  ///< periodic_x: production
    WallsX      ///< walls_x: side walls, validation against Benito et al. (2007) only
};

/// A validated obstacle arrangement.
struct Obstacles {
    std::string source;  ///< File name, for messages

    /// Header keys in file order, unknown keys included (they are ignored, not discarded).
    std::vector<std::pair<std::string, std::string>> header;

    int format = 0;
    std::string generator, generator_version, created;
    std::string mode;  ///< "lattice" or "continuum"
    std::string cls;   ///< "lattice", "perturbed", "stealthy", "rsa", "poisson" or "fluid"
    double Lx = 0.0, Ly = 0.0;
    Boundary boundary = Boundary::PeriodicX;
    double rho_O = 0.0;
    double R = 0.0;
    double d_min = 0.0;           ///< As declared (and verified)
    std::uint64_t seed = 0;
    std::string sha256_body;      ///< As declared (and verified)

    std::optional<double> K;                         ///< d^-1, 2π included
    std::optional<std::int64_t> n_constrained_modes;
    std::optional<std::string> chi_convention;
    std::optional<double> chi;
    std::optional<double> lattice_constant;

    std::vector<Point> points;    ///< Body, in file order
    std::vector<std::string> warnings;

    /// Mean spacing a = rho_O^(-1/2).
    [[nodiscard]] double spacing() const;
    /// Free gap gamma = (a - 2R - d)/d with d = 1.
    [[nodiscard]] double free_gap() const;
    /// kappa = K a / 2π, if K is present.
    [[nodiscard]] std::optional<double> kappa() const;
    /// Value of a header key, or nullptr.
    [[nodiscard]] const std::string* get(const std::string& key) const;
};

/// Reads and validates an obstacle file. Throws std::runtime_error on any violation.
[[nodiscard]] Obstacles read_obstacles(const std::string& path);

/// Same, from the file contents in memory; `source` is used in messages only.
[[nodiscard]] Obstacles parse_obstacles(const std::string& contents, const std::string& source);

/// Smallest centre-to-centre distance. y is never periodic; x uses the minimum image when
/// `periodic_x`. Cell list, O(N). +inf for fewer than two points.
[[nodiscard]] double min_center_distance(const std::vector<Point>& pts, double Lx, double Ly, bool periodic_x);

[[nodiscard]] std::string to_string(Boundary b);

}  // namespace hg
