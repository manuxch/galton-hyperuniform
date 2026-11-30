/// \file lattice.hpp
/// \brief Triangular (hexagonal) obstacle lattices written in the obstacle format v1 (no Box2D).
///
/// Rows are horizontal: row j sits at y = j a sqrt(3)/2 and odd rows are shifted by a/2, so every
/// obstacle has six neighbours at distance a. This is the array of Bruno et al. (2003), whose
/// "lattice period" L is the distance a between the centres of two neighbouring obstacles. The band
/// is [0, columns a) x [0, rows a sqrt(3)/2): the lowest row lies on y = 0 and the highest one a
/// row spacing below the top of the band. Coordinates are written with nine significant digits, as
/// in the format example (examples/example_obstacles.obs, reproduced byte for byte by
/// a = 2, R = 0.2, 8 x 8), and d_min is measured on the written values.

#pragma once

#include <cstdint>
#include <optional>
#include <string>

namespace hg {

/// Independent displacement of every node (perturbed lattice, class perturbed).
enum class Perturbation { None, Disk, Gaussian };

struct LatticeSpec {
    double spacing = 0.0;  ///< a, centre-to-centre distance of neighbours (in d)
    double radius = 0.0;   ///< R, obstacle radius (in d)
    int columns = 0;       ///< Obstacles per row; Lx = columns a
    int rows = 0;          ///< Number of rows; Ly = rows a sqrt(3)/2
    bool periodic_x = true;
    std::string created;   ///< ISO-8601 date written in the header
    std::string generator_version;
    std::string notes;     ///< Optional free text, one line
    /// Perturbed lattice: each node moves by an independent vector, uniform in a disk of radius
    /// perturbation_size (Disk) or Gaussian with that standard deviation per component (Gaussian).
    /// The lattice is then a pattern on the torus (rows must be even, periodic_x), wrapped in x and
    /// y as hyperuniform2D's are; the header gets class perturbed, the seed and
    /// sigma_perturbation, the standard deviation of each displacement component.
    /// Sheared lattice (deterministic lateral displacement, DLD): row j is shifted by `row_shift` * j * a
    /// in x, modulo Lx, and rows are `row_spacing` apart (0: a sqrt(3)/2). The default pattern, odd
    /// rows shifted by a/2 at a sqrt(3)/2, is the triangular lattice. With row_spacing = a and row_shift
    /// = epsilon this is the array of Huang et al. (2004), whose critical size grows with epsilon: a
    /// grain that follows the lattice axis ("bump" mode) drifts epsilon a per row, one that does not
    /// ("zigzag") does not. Not combinable with a perturbation.
    std::optional<double> row_shift;
    double row_spacing = 0.0;
    Perturbation perturbation = Perturbation::None;
    double perturbation_size = 0.0;
    std::uint64_t seed = 0;
};

/// The whole file. Throws std::invalid_argument on an impossible lattice (a <= 2R, fewer than
/// 2 columns or 1 row; for a perturbed one, odd rows, walls, or a disk radius >= (a - 2R) / 2,
/// which could make two obstacles overlap), and std::runtime_error if the result fails the
/// format's own reader. A Gaussian displacement that would overlap an obstacle already placed is
/// drawn again (a slight correlation, reported in the notes as the number of redraws).
[[nodiscard]] std::string triangular_lattice(const LatticeSpec& spec);

}  // namespace hg
