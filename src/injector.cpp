#include "injector.hpp"

#include <cmath>
#include <format>
#include <stdexcept>

#include "box2d_util.hpp"
#include "collision_filter.hpp"
#include "contact_model.hpp"

namespace hg {

b2BodyId create_grain(b2WorldId world, const Params& p, double x, double y, double vx, double vy, const Species& sp) {
    b2BodyDef bdef = b2DefaultBodyDef();
    bdef.type = b2_dynamicBody;
    bdef.position = make_pos(x, y);
    bdef.linearVelocity = {static_cast<float>(vx), static_cast<float>(vy)};
    bdef.enableSleep = false;
    bdef.linearDamping = static_cast<float>(p.plate_damping);
    bdef.angularDamping = static_cast<float>(p.plate_angular_damping);
    const b2BodyId body = b2CreateBody(world, &bdef);
    b2ShapeDef sdef = b2DefaultShapeDef();
    sdef.material = grain_material(p, sp);
    sdef.density = static_cast<float>(sp.density());
    sdef.filter = grain_filter(p.mode);
    sdef.enableContactEvents = true;  // collisions are counted from begin-touch events
    const b2Circle c{{0.0f, 0.0f}, static_cast<float>(sp.radius())};
    b2CreateCircleShape(body, &sdef, &c);
    return body;
}

double draw_injection_x(Rng& rng, double Lx) {
    for (;;) {
        const double x = rng.uniform(0.0, Lx);
        if (static_cast<pos_t>(x) < static_cast<pos_t>(Lx)) return x;
    }
}

double draw_point_injection_x(Rng& rng, double x0, double spread, double Lx) {
    for (;;) {
        double x = std::fmod(x0 + rng.uniform(-spread, spread), Lx);
        if (x < 0.0) x += Lx;
        if (static_cast<pos_t>(x) < static_cast<pos_t>(Lx)) return x;
    }
}

std::optional<double> injection_source(const Params& p, int species_index) {
    if (!p.species_injection_x.empty()) return p.species_injection_x[static_cast<std::size_t>(species_index)];
    return p.injection_x;
}

void check_injection(const Board& board, const Params& p) {
    const Geometry& g = board.geometry();
    for (const double x : p.species_injection_x)
        if (!(x < g.Lx)) throw std::runtime_error(std::format("species_injection_x = {} is outside [0, Lx = {})", x, g.Lx));
    if (!p.species_injection_x.empty() && !(2.0 * p.injection_spread < g.Lx))
        throw std::runtime_error(std::format("injection_spread = {} is not below Lx / 2 = {}", p.injection_spread, g.Lx / 2));
    if (p.injection_x && !(*p.injection_x < g.Lx))
        throw std::runtime_error(std::format("injection_x = {} is outside [0, Lx = {})", *p.injection_x, g.Lx));
    if (p.injection_x && !(2.0 * p.injection_spread < g.Lx))
        throw std::runtime_error(std::format("injection_spread = {} is not below Lx / 2 = {}", p.injection_spread, g.Lx / 2));
}

Grain inject_one(const Board& board, const Params& p, Rng& rng, const Species& sp, int species_index) {
    const Geometry& g = board.geometry();
    const auto src = injection_source(p, species_index);
    const double x = src ? draw_point_injection_x(rng, *src, p.injection_spread, g.Lx) : draw_injection_x(rng, g.Lx);
    return {create_grain(board.world(), p, x, g.y_inject, 0.0, 0.0, sp), x, species_index, sp.radius()};
}

std::vector<Grain> inject_dilute(const Board& board, const Params& p, Rng& rng) {
    check_injection(board, p);
    std::vector<Grain> grains;
    grains.reserve(static_cast<std::size_t>(p.n_grains));
    const auto species = species_list(p);
    for (int i = 0; i < p.n_grains; ++i) {
        const int s = species_of(species, i);
        grains.push_back(inject_one(board, p, rng, species[static_cast<std::size_t>(s)], s));
    }
    return grains;
}

}  // namespace hg
