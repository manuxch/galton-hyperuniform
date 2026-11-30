/// \file contact_model.hpp
/// \brief Contact materials and Box2D world settings.
///
/// Box2D mixes the coefficients of the two shapes in contact (sqrt(mu1 mu2), max(e1, e2)). Here
/// every contact involves a grain, so each material stores the coefficient of *its contact with a
/// grain*, and the mixing callbacks return the value of the partner that is not a grain (or the
/// grain value for grain–grain contacts). The callbacks need no state, which matters because Box2D
/// calls them from worker threads without a context pointer.

#pragma once

#include <cstdint>

#include <box2d/box2d.h>

#include "params.hpp"
#include "species.hpp"

namespace hg {

/// userMaterialId of each kind of shape.
enum class Material : std::uint64_t { Grain = 1, Obstacle = 2, Wall = 3 };

/// Grain diameter and mass in reduced units; the density gives m = 1 for a disc of diameter 1.
inline constexpr double k_grain_radius = 0.5;
inline constexpr double k_grain_density = 4.0 / 3.14159265358979323846;

/// Surface material of each kind of shape, from the parameters.
[[nodiscard]] b2SurfaceMaterial grain_material(const Params& p);
/// Material of a grain of species `sp`. Without per-species coefficients it is grain_material(p). With them, the
/// shape carries the species' obstacle values (grain against obstacle or wall: the grain's value) and the grain-grain
/// values in its user material id, quantised to 16 bits (restitution in [0, 1], friction in [0, 2]): the value of two
/// grains in contact is the mean of the two. The callbacks need no state.
[[nodiscard]] b2SurfaceMaterial grain_material(const Params& p, const Species& sp);
[[nodiscard]] b2SurfaceMaterial obstacle_material(const Params& p);
[[nodiscard]] b2SurfaceMaterial wall_material(const Params& p);

/// World definition with gravity (0, -g) and every solver setting taken from the parameters.
/// It first calls b2SetLengthUnitsPerMeter (a global setting of Box2D, which must be in place
/// before any world, body or shape is created), then sets
/// restitution threshold and iterations, contact hertz, damping ratio and speed, speed cap,
/// continuous collision, workers, and the per-pair mixing callbacks. Sleep is disabled: a resting
/// grain must still be able to be hit.
[[nodiscard]] b2WorldDef make_world_def(const SolverParams& s, double gravity = 1.0);

/// The mixing rules, exposed for the tests.
float mix_friction(float frictionA, std::uint64_t materialA, float frictionB, std::uint64_t materialB);
float mix_restitution(float restitutionA, std::uint64_t materialA, float restitutionB, std::uint64_t materialB);

}  // namespace hg
