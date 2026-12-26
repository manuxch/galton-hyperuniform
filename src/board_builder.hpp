/// \file board_builder.hpp
/// \brief Builds the Box2D world: channel geometry, obstacles, periodic ghost images, side walls.
///
/// Geometry (reduced units, gravity along -y):
///
///     y = top          ----------------------  grains are injected at y_inject = top - d/2
///                        entry zone (entry_zone * a)
///     y = band_top     ----------------------
///                        obstacle band: the obstacle file, shifted up by band_bottom
///     y = band_bottom  ----------------------
///                        exit zone (exit_zone * a)
///     y = 0            ----------------------  absorbing line: a grain whose centre crosses it
///                                              leaves the simulation
///
/// x is in [0, Lx). With periodic_x, every obstacle closer than R + d + k_wrap_slack to an x edge gets a ghost
/// image shifted by ±Lx, so that a grain near one edge feels the obstacles beyond it; grains are
/// wrapped back into [0, Lx) by periodic.hpp. With walls_x, static segments at x = 0 and x = Lx
/// span the whole height.
///
/// Optional static shapes (static_shapes.hpp): circles, capsules and convex polygons, one static body each, in the frame of
/// the obstacle file (shifted up by band_bottom like the pins), with the wall material and filter. Those tagged `gate` can be
/// removed with open_gate().

#pragma once

#include <vector>

#include <box2d/box2d.h>

#include "obstacles_io.hpp"
#include "params.hpp"
#include "static_shapes.hpp"

namespace hg {

struct Geometry {
    double Lx = 0.0;
    double band_bottom = 0.0;
    double band_top = 0.0;
    double top = 0.0;
    double y_inject = 0.0;
    Boundary boundary = Boundary::PeriodicX;
    double R = 0.0;            ///< Obstacle radius
    double ghost_margin = 0.0; ///< Obstacles closer than this to an x edge get a ghost image
};

/// Channel geometry from the parameters and the obstacle file. Throws std::runtime_error if the
/// entry zone is shorter than one grain diameter (the injected grains would overlap obstacles).
[[nodiscard]] Geometry make_geometry(const Params& p, const Obstacles& obs);

/// The world and its static content. Owns the world: destroying the Board destroys it.
class Board {
public:
    /// `shapes` (optional, may be null) is read, not kept. Throws std::runtime_error if a shape is outside the world box
    /// (x in [-3, Lx + 3], y in [0, top] once shifted).
    Board(const Params& p, const Obstacles& obs, const StaticShapes* shapes = nullptr);
    ~Board();
    Board(const Board&) = delete;
    Board& operator=(const Board&) = delete;

    [[nodiscard]] b2WorldId world() const { return world_; }
    [[nodiscard]] const Geometry& geometry() const { return geo_; }
    [[nodiscard]] int n_obstacles() const { return n_obstacles_; }
    [[nodiscard]] int n_ghosts() const { return n_ghosts_; }
    [[nodiscard]] int n_shapes() const { return n_shapes_; }
    /// Destroys the shapes tagged `gate` (no-op if there are none or they are gone). Returns how many were removed.
    int open_gate();

private:
    b2WorldId world_{};
    Geometry geo_;
    int n_obstacles_ = 0;
    int n_ghosts_ = 0;
    int n_shapes_ = 0;
    std::vector<b2BodyId> gate_;
};

}  // namespace hg
