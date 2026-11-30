#include "calibration.hpp"

#include <algorithm>
#include <cmath>
#include <format>

#include <box2d/box2d.h>

#include "box2d_util.hpp"
#include "contact_model.hpp"

namespace hg {

Collision measure_collision(const Params& p, double R, double speed, double impact) {
    Collision c;
    c.speed = speed;
    c.impact = impact;

    b2WorldDef wdef = make_world_def(p.solver, 0.0);
    const b2WorldId world = b2CreateWorld(&wdef);

    // Obstacle: static disc at the origin.
    b2BodyDef odef = b2DefaultBodyDef();
    odef.type = b2_staticBody;
    const b2BodyId obstacle = b2CreateBody(world, &odef);
    b2ShapeDef osh = b2DefaultShapeDef();
    osh.material = obstacle_material(p);
    const b2Circle ocirc{{0.0f, 0.0f}, static_cast<float>(R)};
    b2CreateCircleShape(obstacle, &osh, &ocirc);

    // Grain: starts above the obstacle, offset in x by the impact parameter, moving down.
    const double contact = R + k_grain_radius;
    const double dt = p.solver.time_step;
    const double gap = std::max(0.05, 5.0 * speed * dt);
    const double x0 = impact * contact;
    const double y0 = std::sqrt(contact * contact - x0 * x0) + gap;
    b2BodyDef gdef = b2DefaultBodyDef();
    gdef.type = b2_dynamicBody;
    gdef.position = make_pos(x0, y0);
    gdef.linearVelocity = {0.0f, static_cast<float>(-speed)};
    const b2BodyId grain = b2CreateBody(world, &gdef);
    b2ShapeDef gsh = b2DefaultShapeDef();
    gsh.material = grain_material(p);
    gsh.density = static_cast<float>(k_grain_density);
    const b2Circle gcirc{{0.0f, 0.0f}, static_cast<float>(k_grain_radius)};
    const b2ShapeId grain_shape = b2CreateCircleShape(grain, &gsh, &gcirc);

    // Step until the grain is moving away and is again `gap` beyond contact, with a generous limit
    // (the slowest collisions take long to approach and to recede).
    // Normal at first contact: the path is straight (no gravity), so it is known exactly.
    const double nx = x0 / contact, ny = std::sqrt(contact * contact - x0 * x0) / contact;
    c.min_distance = INFINITY;
    const double slop = 0.005;
    const long max_steps = static_cast<long>(std::ceil(20.0 * (gap + 1.0) / (speed * dt))) + 1000;
    bool touched = false;
    bool hit = false;
    double sx = nx, sy = ny;  // manifold normal (obstacle -> grain) at the hit step
    int resting = 0;  // consecutive steps in contact with negligible normal speed
    for (long step = 0; step < max_steps; ++step) {
        b2World_Step(world, static_cast<float>(dt), p.solver.sub_steps);
        const auto pos = b2Body_GetPosition(grain);
        const double r = std::hypot(double(pos.x), double(pos.y));
        c.min_distance = std::min(c.min_distance, r);
        if (!hit) {
            b2ContactData cd[2];
            const int n = b2Body_GetContactData(grain, cd, 2);
            for (int k = 0; k < n && !hit; ++k)
                for (int q = 0; q < cd[k].manifold.pointCount; ++q)
                    if (cd[k].manifold.points[q].totalNormalImpulse > 0.0f) {
                        hit = true;
                        // The manifold normal points from shape A to shape B.
                        const double sign = B2_ID_EQUALS(cd[k].shapeIdB, grain_shape) ? 1.0 : -1.0;
                        sx = sign * cd[k].manifold.normal.x;
                        sy = sign * cd[k].manifold.normal.y;
                        break;
                    }
        }
        if (r < contact + slop) {
            touched = true;
            ++c.contact_steps;
        }
        const b2Vec2 v = b2Body_GetLinearVelocity(grain);
        if (touched && r > contact + gap && (v.x * pos.x + v.y * pos.y) > 0.0) {
            c.separated = true;
            break;
        }
        // A grain that stays in contact with no normal motion has stuck (no bounce).
        const double vr = (v.x * pos.x + v.y * pos.y) / r;
        resting = (touched && std::abs(vr) < 1e-6 * speed) ? resting + 1 : 0;
        if (resting > 100) break;
    }

    // Velocities in the frame of the contact normal at closest approach.
    const double vx_in = 0.0, vy_in = -speed;
    const b2Vec2 v = b2Body_GetLinearVelocity(grain);
    c.vn_in = vx_in * nx + vy_in * ny;
    c.vt_in = -vx_in * ny + vy_in * nx;
    c.vn_out = v.x * nx + v.y * ny;
    c.vt_out = -v.x * ny + v.y * nx;
    c.e_normal = -c.vn_out / c.vn_in;
    c.e_solver = -(v.x * sx + v.y * sy) / (vx_in * sx + vy_in * sy);
    c.normal_tilt = std::acos(std::clamp(nx * sx + ny * sy, -1.0, 1.0));

    b2DestroyWorld(world);
    return c;
}

double beam_restitution(const Params& p, double R, double speed, int n_impacts) {
    double in = 0.0, out = 0.0;
    for (int i = 0; i < n_impacts; ++i) {
        const Collision c = measure_collision(p, R, speed, (i + 0.5) / n_impacts);
        in += -c.vn_in;
        out += c.vn_out;
    }
    return out / in;
}

std::string restitution_table(const Params& p, double R, const std::vector<double>& speeds,
                              const std::vector<double>& impacts) {
    std::string s;
    s += std::format("# Effective grain-obstacle restitution, Box2D, no gravity, obstacle R = {}\n", R);
    s += std::format("# prescribed e = {}, mu = {}\n", p.obstacle.restitution, p.obstacle.friction);
    s += std::format("# time_step = {}, sub_steps = {}, restitution_threshold = {}, restitution_iterations = {}, "
                     "length_units_per_meter = {}\n",
                     p.solver.time_step, p.solver.sub_steps, p.solver.restitution_threshold,
                     p.solver.restitution_iterations, p.solver.length_units_per_meter);
    s += std::format("# contact_hertz = {}, contact_damping_ratio = {}, contact_speed = {}\n",
                     p.solver.contact_hertz, p.solver.contact_damping_ratio, p.solver.contact_speed);
    s += "# e_normal: along the geometric normal at first contact; e_solver: along Box2D's manifold normal\n";
    s += "# columns: speed impact e_normal rel_error e_solver tilt_deg min_overlap contact_steps vt_in vt_out\n";
    for (const double b : impacts)
        for (const double v : speeds) {
            const Collision c = measure_collision(p, R, v, b);
            const double e0 = p.obstacle.restitution;
            const double rel = e0 > 0.0 ? (c.e_normal - e0) / e0 : c.e_normal;
            s += std::format("{:<10.4g} {:<6.3g} {:<10.5f} {:<+10.4f} {:<10.5f} {:<9.4f} {:<10.3e} {:<6d} {:<+10.4f} {:<+10.4f}{}\n",
                             v, b, c.e_normal, rel, c.e_solver, c.normal_tilt * 180.0 / 3.14159265358979323846,
                             R + k_grain_radius - c.min_distance, c.contact_steps, c.vt_in,
                             c.vt_out, c.separated ? "" : "  (did not separate)");
        }
    s += "\n# Beam average over impact parameters uniform in [0, 1) (40 impacts), the 2 % acceptance criterion\n";
    s += "# columns: speed beam_e rel_error\n";
    for (const double v : speeds) {
        if (v <= p.solver.restitution_threshold) continue;
        const double eb = beam_restitution(p, R, v);
        s += std::format("{:<10.4g} {:<10.5f} {:<+10.4f}\n", v, eb, eb / p.obstacle.restitution - 1.0);
    }
    return s;
}

GrainCollision measure_grain_collision(const Params& p, const Species& a, const Species& b, double speed, double impact) {
    GrainCollision c;
    c.speed = speed;
    c.impact = impact;
    const auto ga = a.custom ? a.grain : p.grain.value_or(ContactPair{});
    const auto gb = b.custom ? b.grain : p.grain.value_or(ContactPair{});
    c.e_prescribed = a.custom ? 0.5 * (ga.restitution + gb.restitution) : ga.restitution;

    b2WorldDef wdef = make_world_def(p.solver, 0.0);
    const b2WorldId world = b2CreateWorld(&wdef);
    const double contact = a.radius() + b.radius();
    const double dt = p.solver.time_step;
    const double gap = std::max(0.05, 5.0 * speed * dt);
    const double x0 = impact * contact;
    const double y0 = std::sqrt(contact * contact - x0 * x0) + gap;
    const auto make = [&](const Species& sp, double x, double y, double vy, b2ShapeId* shape) {
        b2BodyDef d = b2DefaultBodyDef();
        d.type = b2_dynamicBody;
        d.position = make_pos(x, y);
        d.linearVelocity = {0.0f, static_cast<float>(vy)};
        const b2BodyId body = b2CreateBody(world, &d);
        b2ShapeDef sh = b2DefaultShapeDef();
        sh.material = grain_material(p, sp);
        sh.density = static_cast<float>(sp.density());
        const b2Circle circ{{0.0f, 0.0f}, static_cast<float>(sp.radius())};
        *shape = b2CreateCircleShape(body, &sh, &circ);
        return body;
    };
    b2ShapeId sa{}, sb{};
    const b2BodyId A = make(a, x0, y0, -speed, &sa);
    const b2BodyId B = make(b, 0.0, 0.0, 0.0, &sb);
    const double nx = x0 / contact, ny = std::sqrt(contact * contact - x0 * x0) / contact;
    const double ma = static_cast<double>(b2Body_GetMass(A)), mb = static_cast<double>(b2Body_GetMass(B));
    const double px_in = 0.0, py_in = -ma * speed;

    const long max_steps = static_cast<long>(std::ceil(20.0 * (gap + 1.0) / (speed * dt))) + 1000;
    bool touched = false, hit = false;
    double sx = nx, sy = ny;
    int resting = 0;
    for (long step = 0; step < max_steps; ++step) {
        b2World_Step(world, static_cast<float>(dt), p.solver.sub_steps);
        const auto pa = b2Body_GetPosition(A), pb = b2Body_GetPosition(B);
        const double rx = double(pa.x) - double(pb.x), ry = double(pa.y) - double(pb.y), r = std::hypot(rx, ry);
        if (!hit) {
            b2ContactData cd[2];
            const int n = b2Body_GetContactData(A, cd, 2);
            for (int k = 0; k < n && !hit; ++k)
                for (int q = 0; q < cd[k].manifold.pointCount; ++q)
                    if (cd[k].manifold.points[q].totalNormalImpulse > 0.0f) {
                        hit = true;
                        const double sign = B2_ID_EQUALS(cd[k].shapeIdA, sb) ? 1.0 : -1.0;   // normal from B to A
                        sx = sign * cd[k].manifold.normal.x;
                        sy = sign * cd[k].manifold.normal.y;
                        break;
                    }
        }
        if (r < contact + 0.005) touched = true;
        const b2Vec2 va = b2Body_GetLinearVelocity(A), vb = b2Body_GetLinearVelocity(B);
        const double vr = ((va.x - vb.x) * rx + (va.y - vb.y) * ry) / r;
        if (touched && r > contact + gap && vr > 0.0) {
            c.separated = true;
            break;
        }
        resting = (touched && std::abs(vr) < 1e-6 * speed) ? resting + 1 : 0;
        if (resting > 100) break;
    }
    const b2Vec2 va = b2Body_GetLinearVelocity(A), vb = b2Body_GetLinearVelocity(B);
    const double rvx = double(va.x) - double(vb.x), rvy = double(va.y) - double(vb.y);
    const double in_n = -speed * ny, in_t = -speed * nx;   // relative velocity before: (0, -speed)
    c.vt_in = in_t;
    c.vt_out = rvx * -ny + rvy * nx;
    c.e_normal = -(rvx * nx + rvy * ny) / in_n;
    c.e_solver = -(rvx * sx + rvy * sy) / (-speed * sy);
    const double px = ma * va.x + mb * vb.x, py = ma * va.y + mb * vb.y;
    c.momentum_error = std::hypot(px - px_in, py - py_in) / std::abs(py_in);
    b2DestroyWorld(world);
    return c;
}

double grain_beam_restitution(const Params& p, const Species& a, const Species& b, double speed, int n_impacts) {
    double in = 0.0, out = 0.0;
    for (int i = 0; i < n_impacts; ++i) {
        const double impact = (i + 0.5) / n_impacts;
        const GrainCollision c = measure_grain_collision(p, a, b, speed, impact);
        const double ny = std::sqrt(1.0 - impact * impact);
        in += speed * ny;
        out += c.e_normal * speed * ny;
    }
    return out / in;
}

std::string grain_restitution_table(const Params& p, const Species& a, const Species& b, const std::vector<double>& speeds,
                                    const std::vector<double>& impacts) {
    std::string s;
    s += std::format("# Effective grain-grain restitution, Box2D, no gravity; grain a: d = {}, m = {}, grain b: d = {}, m = {}\n",
                     a.diameter, a.mass, b.diameter, b.mass);
    s += std::format("# time_step = {}, sub_steps = {}, restitution_threshold = {}, restitution_iterations = {}, "
                     "length_units_per_meter = {}\n",
                     p.solver.time_step, p.solver.sub_steps, p.solver.restitution_threshold, p.solver.restitution_iterations,
                     p.solver.length_units_per_meter);
    s += "# e_normal: along the line of centres at first contact; e_solver: along Box2D's manifold normal\n";
    s += "# columns: speed impact e_prescribed e_normal rel_error e_solver vt_in vt_out momentum_error\n";
    for (const double bb : impacts)
        for (const double v : speeds) {
            const GrainCollision c = measure_grain_collision(p, a, b, v, bb);
            const double rel = c.e_prescribed > 0.0 ? (c.e_normal - c.e_prescribed) / c.e_prescribed : c.e_normal;
            s += std::format("{:<10.4g} {:<6.3g} {:<8.4f} {:<10.5f} {:<+10.4f} {:<10.5f} {:<+10.4f} {:<+10.4f} {:<9.2e}{}\n", v, bb,
                             c.e_prescribed, c.e_normal, rel, c.e_solver, c.vt_in, c.vt_out, c.momentum_error,
                             c.separated ? "" : "  (did not separate)");
        }
    return s;
}

}  // namespace hg
