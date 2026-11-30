/// \file injector.hpp
/// \brief Creation of the grains.
///
/// Dilute protocol: N grains with x uniform in [0, Lx), y = y_inject and
/// zero velocity, all at t = 0, or n_live at a time with recycling (simulation.hpp). They do not
/// interact with each other (collision_filter.hpp), so overlaps between grains are harmless. The
/// dense mode feeds grains at a constant rate instead (simulation.hpp).

#pragma once

#include <optional>

#include <vector>

#include <box2d/box2d.h>

#include "board_builder.hpp"
#include "params.hpp"
#include "species.hpp"
#include "random.hpp"

namespace hg {

/// A grain in the world, with its injection position.
struct Grain {
    b2BodyId body{};
    double x_inject = 0.0;
    int species = 0;       ///< Index in species_list(p)
    double radius = 0.5;
};

/// One grain body at (x, y) with velocity (vx, vy), of species `sp` (default: d = 1, m = 1).
[[nodiscard]] b2BodyId create_grain(b2WorldId world, const Params& p, double x, double y, double vx = 0.0,
                                    double vy = 0.0, const Species& sp = Species{});

/// Injection abscissa of the dilute protocol: uniform in [0, Lx), also after rounding to the
/// position type of Box2D.
[[nodiscard]] double draw_injection_x(Rng& rng, double Lx);

/// Point injection: x0 + u, u uniform in [-spread, spread], reduced modulo Lx into [0, Lx).
[[nodiscard]] double draw_point_injection_x(Rng& rng, double x0, double spread, double Lx);

/// Source of a grain of species s: species_injection_x[s], injection_x, or none (uniform injection).
[[nodiscard]] std::optional<double> injection_source(const Params& p, int species_index);

/// Throws if the injection parameters do not fit the board, or for dense mode (not implemented).
void check_injection(const Board& board, const Params& p);

/// One grain of the dilute protocol at y_inject, at rest, with the next injection abscissa drawn
/// from `rng` (uniform or point injection). Does not call check_injection.
[[nodiscard]] Grain inject_one(const Board& board, const Params& p, Rng& rng, const Species& sp = Species{},
                               int species_index = 0);

/// Creates the p.n_grains grains of the dilute protocol at once (check_injection, then inject_one
/// per grain). DiluteRun injects them one by one instead, so that it can recycle (n_live).
[[nodiscard]] std::vector<Grain> inject_dilute(const Board& board, const Params& p, Rng& rng);

}  // namespace hg
