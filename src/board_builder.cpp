#include "board_builder.hpp"

#include <cmath>
#include <cstdint>
#include <format>
#include <map>
#include <stdexcept>
#include <utility>

#include "box2d_util.hpp"
#include "collision_filter.hpp"
#include "contact_model.hpp"
#include "periodic.hpp"
#include "species.hpp"

namespace hg {

Geometry make_geometry(const Params& p, const Obstacles& obs) {
    Geometry g;
    const double rg = max_radius(species_list(p));   // the largest grain sets the clearances
    const double a = obs.spacing();
    g.Lx = obs.Lx;
    g.band_bottom = p.exit_zone * a;
    g.band_top = g.band_bottom + obs.Ly;
    g.top = g.band_top + p.entry_zone * a;
    g.y_inject = g.top - rg;
    g.boundary = obs.boundary;
    g.R = obs.R;
    g.ghost_margin = obs.R + 2.0 * rg + k_wrap_slack;
    if (p.entry_zone * a < 2.0 * rg)
        throw std::runtime_error(std::format(
            "entry_zone * a = {} is shorter than one grain diameter: injected grains would overlap the band",
            p.entry_zone * a));
    if (obs.boundary == Boundary::PeriodicX && g.Lx < 2.0 * g.ghost_margin + 2.0 * rg)
        throw std::runtime_error(std::format("Lx = {} is too small for periodic ghost images", g.Lx));
    return g;
}

Board::Board(const Params& p, const Obstacles& obs) : geo_(make_geometry(p, obs)) {
    const b2WorldDef wdef = make_world_def(p.solver, 1.0);
    world_ = b2CreateWorld(&wdef);

    // Obstacles, and their ghosts, are circles grouped in square tiles of side k_tile: one static
    // body per tile, at a double-precision origin, so that the float centres of the circles are
    // local coordinates smaller than k_tile and keep ~1e-7 d accuracy anywhere in the box.
    constexpr double k_tile = 8.0;
    b2ShapeDef sdef = b2DefaultShapeDef();
    sdef.material = obstacle_material(p);
    sdef.filter = obstacle_filter();
    std::map<std::pair<long, long>, b2BodyId> tiles;
    // Each circle carries (obstacle index + 1) as shape user data, the same for a ghost image and
    // its original, so that a contact names the obstacle of the file.
    const auto add = [&](double x, double y, std::size_t index) {
        y += geo_.band_bottom;
        const long i = static_cast<long>(std::floor(x / k_tile)), j = static_cast<long>(std::floor(y / k_tile));
        auto it = tiles.find({i, j});
        if (it == tiles.end()) {
            b2BodyDef bdef = b2DefaultBodyDef();
            bdef.type = b2_staticBody;
            bdef.position = make_pos(static_cast<double>(i) * k_tile, static_cast<double>(j) * k_tile);
            it = tiles.emplace(std::pair{i, j}, b2CreateBody(world_, &bdef)).first;
        }
        const double ox = static_cast<double>(i) * k_tile, oy = static_cast<double>(j) * k_tile;
        const b2Circle c{{static_cast<float>(x - ox), static_cast<float>(y - oy)}, static_cast<float>(obs.R)};
        sdef.userData = reinterpret_cast<void*>(static_cast<std::uintptr_t>(index + 1));
        b2CreateCircleShape(it->second, &sdef, &c);
    };
    for (std::size_t k = 0; k < obs.points.size(); ++k) {
        const auto& q = obs.points[k];
        add(q.x, q.y, k);
        ++n_obstacles_;
        if (geo_.boundary == Boundary::PeriodicX) {
            if (q.x < geo_.ghost_margin) {
                add(q.x + geo_.Lx, q.y, k);
                ++n_ghosts_;
            }
            if (q.x > geo_.Lx - geo_.ghost_margin) {
                add(q.x - geo_.Lx, q.y, k);
                ++n_ghosts_;
            }
        }
    }

    if (geo_.boundary == Boundary::WallsX) {
        b2ShapeDef wdef_shape = b2DefaultShapeDef();
        wdef_shape.material = wall_material(p);
        wdef_shape.filter = wall_filter();
        // One static body per wall, at its double-precision abscissa.
        for (const double x : {0.0, geo_.Lx}) {
            b2BodyDef bdef = b2DefaultBodyDef();
            bdef.type = b2_staticBody;
            bdef.position = make_pos(x, 0.0);
            const b2BodyId wall = b2CreateBody(world_, &bdef);
            const b2Segment s{{0.0f, -1.0f}, {0.0f, static_cast<float>(geo_.top + 1.0)}};
            b2CreateSegmentShape(wall, &wdef_shape, &s);
        }
    }
}

Board::~Board() {
    if (b2World_IsValid(world_)) b2DestroyWorld(world_);
}

}  // namespace hg
