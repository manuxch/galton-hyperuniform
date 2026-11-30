/// \file species.hpp
/// \brief Species of grain: diameter, mass and share of the feed (no Box2D).
///
/// A run may feed several species of disc. The default is one species, the
/// reference grain d = 1, m = 1, and nothing changes then. A grain's species follows from its id by
/// a fixed rule, so the files need no extra column and the analysis can repeat the assignment: the
/// species of grain i is the first whose cumulative fraction exceeds u_i = frac((i + 1/2) phi), with
/// phi the golden ratio conjugate (an equidistributed sequence: the shares are met at every n, to
/// O(log n / n), with no random numbers and no state).

#pragma once

#include <vector>

#include "params.hpp"

namespace hg {

struct Species {
    double diameter = 1.0;
    double mass = 1.0;      ///< In units of the reference grain
    double fraction = 1.0;  ///< Share of the grains, in number
    int index = 0;          ///< Position in species_list
    /// Contact coefficients when the run gives any per species (custom): against obstacles and walls, and against
    /// grains (the value of two species in contact is the mean of the two).
    bool custom = false;
    ContactPair obstacle, grain;
    [[nodiscard]] double radius() const { return 0.5 * diameter; }
    /// Box2D density that gives the mass: m / (pi r^2); the reference grain gets exactly 4/pi.
    [[nodiscard]] double density() const;
};

/// The species of the run (at least one), fractions normalised to sum to 1.
[[nodiscard]] std::vector<Species> species_list(const Params& p);

/// Index of the species of grain `id` (0 for a single species).
[[nodiscard]] int species_of(const std::vector<Species>& species, long id);

[[nodiscard]] double max_radius(const std::vector<Species>& species);

}  // namespace hg
