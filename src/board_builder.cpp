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

Board::Board(const Params& p, const Obstacles& obs, const StaticShapes* shapes) : geo_(make_geometry(p, obs)) {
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

    if (shapes) try {
        // One static body per shape, at the double-precision position of its first point; the shape is built from float
        // coordinates relative to it. Wall material and filter: the grain meets the shapes as it meets a wall.
        b2ShapeDef sh = b2DefaultShapeDef();
        sh.material = wall_material(p);
        sh.filter = wall_filter();
        for (std::size_t i = 0; i < shapes->shapes.size(); ++i) {
            const Shape& s = shapes->shapes[i];
            const Box b = shape_bounds(s);
            if (b.xmin < -3.0 || b.xmax > geo_.Lx + 3.0 || b.ymin + geo_.band_bottom < 0.0 || b.ymax + geo_.band_bottom > geo_.top)
                throw std::runtime_error(std::format(
                    "{}: shape {} spans x in [{:.4g}, {:.4g}], y in [{:.4g}, {:.4g}] (world, after the shift by {:.6g}), outside the box "
                    "x in [-3, {:.6g}], y in [0, {:.6g}]",
                    shapes->source, i + 1, b.xmin, b.xmax, b.ymin + geo_.band_bottom, b.ymax + geo_.band_bottom, geo_.band_bottom,
                    geo_.Lx + 3.0, geo_.top));
            const double ox = s.pts[0].x, oy = s.pts[0].y + geo_.band_bottom;
            b2BodyDef bdef = b2DefaultBodyDef();
            bdef.type = b2_staticBody;
            bdef.position = make_pos(ox, oy);
            const b2BodyId body = b2CreateBody(world_, &bdef);
            const auto local = [&](const Point& q) {
                return b2Vec2{static_cast<float>(q.x - ox), static_cast<float>(q.y + geo_.band_bottom - oy)};
            };
            switch (s.kind) {
                case Shape::Kind::Circle: {
                    const b2Circle c{local(s.pts[0]), static_cast<float>(s.r)};
                    b2CreateCircleShape(body, &sh, &c);
                    break;
                }
                case Shape::Kind::Capsule: {
                    const b2Capsule c{local(s.pts[0]), local(s.pts[1]), static_cast<float>(s.r)};
                    b2CreateCapsuleShape(body, &sh, &c);
                    break;
                }
                case Shape::Kind::Polygon: {
                    std::vector<b2Vec2> v;
                    for (const auto& q : s.pts) v.push_back(local(q));
                    const b2Hull hull = b2ComputeHull(v.data(), static_cast<int>(v.size()));
                    if (hull.count != static_cast<int>(v.size()))
                        throw std::runtime_error(std::format("{}: shape {}: Box2D rejected the polygon (hull of {} of {} vertices)", shapes->source, i + 1,
                                                             hull.count, v.size()));
                    const b2Polygon poly = b2MakePolygon(&hull, 0.0f);
                    b2CreatePolygonShape(body, &sh, &poly);
                    break;
                }
            }
            if (s.gate) gate_.push_back(body);
            ++n_shapes_;
        }
    } catch (...) {
        b2DestroyWorld(world_);   // the destructor does not run for a constructor that throws
        throw;
    }
}

int Board::open_gate() {
    int n = 0;
    for (const b2BodyId b : gate_)
        if (b2Body_IsValid(b)) {
            b2DestroyBody(b);
            ++n;
        }
    gate_.clear();
    return n;
}

Board::~Board() {
    if (b2World_IsValid(world_)) b2DestroyWorld(world_);
}

}  // namespace hg
