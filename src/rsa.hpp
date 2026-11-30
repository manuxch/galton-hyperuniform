/// \file rsa.hpp
/// \brief Random sequential adsorption (RSA) obstacle patterns in the obstacle format v1 (no Box2D).
///
/// Points are drawn uniformly in [0, Lx) x [0, Ly) one at a time; a draw closer than the exclusion
/// distance to a point already placed (minimum image on the torus, in x and y, as the perturbed
/// lattices and hyperuniform2D's patterns are) is rejected, until n points are placed. With the
/// exclusion distance 2R this is the hard-core non-hyperuniform reference: at rho_O = 0.2 and R = 0.2 the covered fraction is 0.025, far below
/// RSA saturation (0.547), and the pattern differs from a Poisson one only inside the core.

#pragma once

#include <cstdint>
#include <string>

namespace hg {

struct RsaSpec {
    double Lx = 0.0;
    double Ly = 0.0;
    int n = 0;                 ///< Number of obstacles
    double radius = 0.0;       ///< R, obstacle radius (in d)
    double exclusion = 0.0;    ///< Minimum centre distance; 0 means 2R
    std::uint64_t seed = 0;
    std::string created;       ///< ISO-8601 date written in the header
    std::string generator_version;
    std::string notes;         ///< Optional free text, one line
};

/// The whole file (class rsa, boundary periodic_x). Throws std::invalid_argument on an impossible
/// specification (non-positive sizes, an exclusion below 2R, a covered fraction n pi (D/2)^2 /
/// (Lx Ly) above 0.5, close to the RSA jamming limit) and std::runtime_error when 1000 n draws do
/// not place all the points, or if the result fails the format's own reader.
[[nodiscard]] std::string random_sequential(const RsaSpec& spec);

}  // namespace hg
