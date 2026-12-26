#include "simulation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <fstream>
#include <stdexcept>

#include "box2d_util.hpp"
#include "collision_filter.hpp"
#include "contact_model.hpp"
#include "periodic.hpp"
#include "text.hpp"

namespace hg {

namespace {

/// Grain bodies carry (index + 1) as user data; static bodies carry nothing.
void* tag(std::size_t index) { return reinterpret_cast<void*>(static_cast<std::uintptr_t>(index + 1)); }

long grain_index(b2ShapeId shape) {
    const auto v = reinterpret_cast<std::uintptr_t>(b2Body_GetUserData(b2Shape_GetBody(shape)));
    return v == 0 ? -1 : static_cast<long>(v - 1);
}

/// Obstacle circles carry (obstacle index + 1) as shape user data (board_builder.cpp); walls nothing.
int obstacle_index(b2ShapeId shape) {
    const auto v = reinterpret_cast<std::uintptr_t>(b2Shape_GetUserData(shape));
    return v == 0 ? -1 : static_cast<int>(v - 1);
}

/// The shapes are given exactly when the parameters name a shapes file.
const StaticShapes* consistent_shapes(const Params& p, const Obstacles& obs, const StaticShapes* shapes) {
    if (p.shapes_file && !shapes) throw std::runtime_error("shapes_file is set but no static shapes were given to the run");
    if (!p.shapes_file && shapes) throw std::runtime_error("static shapes were given but shapes_file is not set");
    if (shapes) check_against_obstacles(*shapes, obs);
    return shapes;
}

/// Header lines about the static shapes (empty without them, so that the files of runs without shapes are unchanged).
std::string shapes_header(const DiluteRun& run, const Params& p) {
    const StaticShapes* sh = run.shapes();
    if (!sh) return {};
    const RunSummary& s = run.summary();
    std::string h = std::format("# shapes_file: {}\n# shapes_sha256_body: {}\n# shapes: {} ({} gate)\n", sh->source, sh->sha256_body,
                                sh->shapes.size(), sh->n_gate());
    if (p.hopper_fill)
        h += std::format("# hopper_fill: true\n# hopper_settle_time: {}\n# t_release: {}\n# release_max_speed: {}\n# gate_shapes_removed: {}\n",
                         format_double(p.hopper_settle_time), format_double(s.t_release), format_double(s.release_max_speed), s.gate_removed);
    return h;
}

}  // namespace

DiluteRun::DiluteRun(const Params& p, const Obstacles& obs, const StaticShapes* shapes)
    : p_(p), species_(species_list(p)), obs_(obs), shapes_(shapes ? std::optional<StaticShapes>(*shapes) : std::nullopt),
      board_(std::make_unique<Board>(p, obs, consistent_shapes(p, obs, shapes))),
      rng_(p.seed) {
    dense_ = p.mode == Mode::Dense;
    if (shapes_) {
        if (p_.hopper_fill && shapes_->n_gate() == 0)
            throw std::runtime_error(std::format("{}: hopper_fill is on but the file has no shape tagged 'gate'", shapes_->source));
        if (!p_.hopper_fill && shapes_->n_gate() > 0)
            throw std::runtime_error(std::format("{}: the file has shapes tagged 'gate' but hopper_fill is off (the gate would never open)", shapes_->source));
        if (p_.output.bins_file && shapes_->n_bins() == 0)
            throw std::runtime_error(std::format("{}: bins_file is set but the file declares no bins", shapes_->source));
        if (shapes_->count_line_y) {
            count_line_ = *shapes_->count_line_y + board_->geometry().band_bottom;
            // The line must be crossed downwards by the grains: below the injection height and above the absorbing line (world y = 0).
            if (!(count_line_ > 0.0 && count_line_ < board_->geometry().y_inject))
                throw std::runtime_error(std::format(
                    "{}: count_line_y = {} (world {}) is outside the open interval (0, {}) between the absorbing line and the injection height (world)",
                    shapes_->source, format_double(*shapes_->count_line_y), format_double(count_line_), format_double(board_->geometry().y_inject)));
        }
        filling_ = p_.hopper_fill;
        settle_steps_ = static_cast<long>(std::ceil(p_.hopper_settle_time / p_.solver.time_step - 1e-9));
    }
    check_injection(*board_, p_);
    if (dense_ && p_.output.collision_file) throw std::runtime_error("collision_file is not available in dense mode");
    log_collisions_ = p_.output.collision_file.has_value();
    if (p_.output.trap_file && species_.size() > 1)
        throw std::runtime_error("trap_file records visits for one grain size: it cannot be used with several species");
    if (p_.output.trap_file) {
        // Sites in the world frame: the obstacle file's y is shifted by the bottom of the band.
        const Geometry& geo = board_->geometry();
        visits_ = std::make_unique<TrapVisitRecorder>(trap_sites(obs_, 2.0 * species_[0].radius(), geo.band_bottom), geo.Lx, geo.boundary == Boundary::PeriodicX,
                                                      p_.output.trap_radius);
    }
    max_steps_ = static_cast<long>(std::ceil(p_.max_time / p_.solver.time_step - 1e-9));
    const int slots = p_.n_live > 0 ? p_.n_live : p_.n_grains;
    grains_.resize(static_cast<std::size_t>(slots));
    if (dense_) {
        for (auto& g : grains_) g.alive = false;   // empty slots; the feed fills them
    } else {
        for (std::size_t i = 0; i < grains_.size(); ++i) inject(i);
    }
}

bool DiluteRun::free_at(double x, double y, double radius) const {
    const Geometry& geo = board_->geometry();
    for (const auto& g : grains_) {
        if (!g.alive) continue;
        const auto pos = b2Body_GetPosition(g.grain.body);
        double dx = std::abs(double(pos.x) - x);
        if (geo.boundary == Boundary::PeriodicX) dx = std::min(dx, geo.Lx - std::fmod(dx, geo.Lx));
        const double dy = double(pos.y) - y, gap = radius + g.grain.radius + 0.01;
        if (dx * dx + dy * dy < gap * gap) return false;
    }
    return true;
}

void DiluteRun::feed() {
    const Geometry& geo = board_->geometry();
    credit_ = std::min(credit_ + *p_.feed_rate * geo.Lx * p_.solver.time_step, 50.0);
    if (next_id_ < p_.n_grains) summary_.max_feed_credit = std::max(summary_.max_feed_credit, credit_);   // while feeding
    while (credit_ >= 1.0 && next_id_ < p_.n_grains) {
        std::size_t slot = grains_.size();
        for (std::size_t i = 0; i < grains_.size(); ++i)
            if (!grains_[i].alive) {
                slot = i;
                break;
            }
        if (slot == grains_.size()) {
            ++summary_.feed_blocked;
            return;
        }
        // The species is fixed by the id (no random numbers), so drawing it first keeps the random sequence of earlier runs.
        const auto src = injection_source(p_, species_of(species_, next_id_));
        const double x = src ? draw_point_injection_x(rng_, *src, p_.injection_spread, geo.Lx) : draw_injection_x(rng_, geo.Lx);
        const double r = species_[static_cast<std::size_t>(species_of(species_, next_id_))].radius();
        if (!free_at(x, geo.y_inject, r)) {
            ++summary_.feed_rejected;
            return;   // try again next step with a new position
        }
        Live& g = grains_[slot];
        g = Live{};
        const int sp = species_of(species_, next_id_);
        g.grain = {create_grain(board_->world(), p_, x, geo.y_inject, 0.0, 0.0, species_[static_cast<std::size_t>(sp)]), x, sp,
                   species_[static_cast<std::size_t>(sp)].radius()};
        g.step0 = summary_.steps;
        g.traj.id = next_id_++;
        g.traj.x_inject = x;
        g.traj.species = sp;
        g.traj.t_inject = time();
        g.traj.dx_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
        g.traj.t_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
        b2Body_SetUserData(g.grain.body, tag(slot));
        ++active_;
        ++summary_.fed;
        last_feed_step_ = summary_.steps;
        credit_ -= 1.0;
    }
}

long DiluteRun::inject_grain(double x, double y, double vx, double vy) {
    if (!dense_ || next_id_ >= p_.n_grains) return -1;
    for (std::size_t i = 0; i < grains_.size(); ++i) {
        if (grains_[i].alive) continue;
        const int sp = species_of(species_, next_id_);
        Live& g = grains_[i];
        g = Live{};
        g.grain = {create_grain(board_->world(), p_, x, y, vx, vy, species_[static_cast<std::size_t>(sp)]), x, sp,
                   species_[static_cast<std::size_t>(sp)].radius()};
        g.step0 = summary_.steps;
        g.traj.id = next_id_++;
        g.traj.x_inject = x;
        g.traj.species = sp;
        g.traj.t_inject = time();
        g.traj.dx_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
        g.traj.t_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
        b2Body_SetUserData(g.grain.body, tag(i));
        ++active_;
        ++summary_.fed;
        last_feed_step_ = summary_.steps;
        return static_cast<long>(i);
    }
    return -1;
}

bool DiluteRun::grain_state(std::size_t slot, double& x, double& y, double& vx, double& vy) const {
    if (slot >= grains_.size() || !grains_[slot].alive) return false;
    const b2BodyId b = grains_[slot].grain.body;
    const auto p = b2Body_GetPosition(b);
    const b2Vec2 v = b2Body_GetLinearVelocity(b);
    x = p.x, y = p.y, vx = v.x, vy = v.y;
    return true;
}

void DiluteRun::sync_images() {
    const Geometry& geo = board_->geometry();
    const double zone = 2.0 * max_radius(species_) + 0.3;
    for (auto& g : grains_) {
        if (!g.alive) continue;
        const b2BodyId body = g.grain.body;
        const auto pos = b2Body_GetPosition(body);
        const double x = pos.x;
        double shift = 0.0;
        if (x < zone) shift = geo.Lx;
        else if (x > geo.Lx - zone) shift = -geo.Lx;
        if (shift == 0.0) {
            if (B2_IS_NON_NULL(g.image)) {
                b2DestroyBody(g.image);
                g.image = b2_nullBodyId;
            }
            continue;
        }
        if (B2_IS_NULL(g.image)) {
            b2BodyDef bdef = b2DefaultBodyDef();
            bdef.type = b2_dynamicBody;
            bdef.enableSleep = false;
            bdef.position = make_pos(x + shift, pos.y);
            g.image = b2CreateBody(board_->world(), &bdef);
            b2ShapeDef sdef = b2DefaultShapeDef();
            sdef.material = grain_material(p_, species_[static_cast<std::size_t>(g.grain.species)]);
            sdef.density = static_cast<float>(species_[static_cast<std::size_t>(g.grain.species)].density());
            sdef.filter = image_filter();
            const b2Circle c{{0.0f, 0.0f}, static_cast<float>(g.grain.radius)};
            b2CreateCircleShape(g.image, &sdef, &c);
        }
        b2Body_SetTransform(g.image, make_pos(x + shift, pos.y), b2Body_GetRotation(body));
        b2Body_SetLinearVelocity(g.image, b2Body_GetLinearVelocity(body));
        b2Body_SetAngularVelocity(g.image, b2Body_GetAngularVelocity(body));
    }
}

void DiluteRun::inject(std::size_t slot) {
    Live& g = grains_[slot];
    g = Live{};
    const int sp = species_of(species_, next_id_);
    g.grain = inject_one(*board_, p_, rng_, species_[static_cast<std::size_t>(sp)], sp);
    g.step0 = summary_.steps;
    g.traj.id = next_id_++;
    g.traj.x_inject = g.grain.x_inject;
    g.traj.species = sp;
    g.traj.t_inject = time();
    g.traj.dx_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
    g.traj.t_depth.assign(p_.sample_depths.size(), std::numeric_limits<double>::quiet_NaN());
    b2Body_SetUserData(g.grain.body, tag(slot));
    ++active_;
}

void DiluteRun::finish(Live& g, bool trapped) {
    const Geometry& geo = board_->geometry();
    const auto pos = b2Body_GetPosition(g.grain.body);
    const double x = pos.x;
    g.traj.x_exit = geo.boundary == Boundary::PeriodicX ? reduce_x(x, geo.Lx) : x;
    g.traj.dx = x - static_cast<double>(g.jumps) * geo.Lx - g.traj.x_inject;
    g.traj.trapped = trapped;
    g.traj.y_end = pos.y;
    const b2Vec2 v = b2Body_GetLinearVelocity(g.grain.body);
    g.traj.vx_end = v.x;
    g.traj.vy_end = v.y;
    if (visits_) visits_->finish(g.traj.id, age(g), g.traj.x_exit, pos.y, trapped);
    if (log_collisions_) close_contacts(static_cast<std::size_t>(&g - grains_.data()));
    if (!trapped) g.traj.t_exit = age(g);
    done_.push_back(g.traj);
    b2DestroyBody(g.grain.body);
    if (B2_IS_NON_NULL(g.image)) b2DestroyBody(g.image);
    g.image = b2_nullBodyId;
    g.alive = false;
    --active_;
    if (trapped) ++summary_.trapped;
    else {
        ++summary_.exited;
        last_exit_step_ = summary_.steps;
    }
}

void DiluteRun::release_gate() {
    double vmax = 0.0;
    for (const auto& g : grains_) {
        if (!g.alive) continue;
        const b2Vec2 v = b2Body_GetLinearVelocity(g.grain.body);
        vmax = std::max(vmax, std::hypot(double(v.x), double(v.y)));
    }
    summary_.gate_removed = board_->open_gate();
    summary_.t_release = time();
    summary_.release_max_speed = vmax;
    filling_ = false;
    last_feed_step_ = summary_.steps;   // the horizon, and the quiet window, count from the release
}

void DiluteRun::end_dense(const char* reason) {
    for (auto& g : grains_)
        if (g.alive) finish(g, true);
    summary_.stop = reason;
    ended_ = true;
}

bool DiluteRun::step() {
    if (ended_) return false;
    if (dense_) {
        if (active_ == 0 && next_id_ >= p_.n_grains) {
            end_dense("empty");
            return false;
        }
        feed();
    } else if (active_ == 0) {
        return false;
    }
    const Geometry& geo = board_->geometry();
    if (dense_ && geo.boundary == Boundary::PeriodicX) sync_images();
    const b2WorldId world = board_->world();
    if (log_collisions_)
        for (auto& g : grains_) {
            if (!g.alive) continue;
            const auto pos = b2Body_GetPosition(g.grain.body);
            const b2Vec2 v = b2Body_GetLinearVelocity(g.grain.body);
            g.x0 = pos.x;
            g.y0 = pos.y;
            g.vx0 = v.x;
            g.vy0 = v.y;
            g.w0 = b2Body_GetAngularVelocity(g.grain.body);
            g.jumps0 = g.jumps;
        }
    b2World_Step(world, static_cast<float>(p_.solver.time_step), p_.solver.sub_steps);
    ++summary_.steps;

    // Collisions: begin-touch events between a grain and anything else (grains never touch each
    // other in dilute mode).
    const b2ContactEvents ev = b2World_GetContactEvents(world);
    for (int k = 0; k < ev.beginCount; ++k) {
        const long a = grain_index(ev.beginEvents[k].shapeIdA), b = grain_index(ev.beginEvents[k].shapeIdB);
        if (a >= 0) ++grains_[static_cast<std::size_t>(a)].traj.hits;
        if (b >= 0) ++grains_[static_cast<std::size_t>(b)].traj.hits;
        if (log_collisions_) {
            if (a >= 0) begin_contact(static_cast<std::size_t>(a), ev.beginEvents[k].shapeIdB, ev.beginEvents[k].contactId);
            if (b >= 0) begin_contact(static_cast<std::size_t>(b), ev.beginEvents[k].shapeIdA, ev.beginEvents[k].contactId);
        }
    }
    if (log_collisions_) {
        // End events of contacts destroyed with a grain body name invalid shapes: those episodes
        // were already closed by finish().
        for (int k = 0; k < ev.endCount; ++k) {
            const b2ShapeId sa = ev.endEvents[k].shapeIdA, sb = ev.endEvents[k].shapeIdB;
            if (!b2Shape_IsValid(sa) || !b2Shape_IsValid(sb)) continue;
            const long a = grain_index(sa), b = grain_index(sb);
            if (a >= 0) end_contact(static_cast<std::size_t>(a), sb);
            if (b >= 0) end_contact(static_cast<std::size_t>(b), sa);
        }
        accumulate_contacts();
    }

    for (auto& g : grains_) {
        if (!g.alive) continue;
        const b2BodyId body = g.grain.body;
        if (geo.boundary == Boundary::PeriodicX) {
            const double x_before = b2Body_GetPosition(body).x;
            const Wrap w = wrap_x(body, geo.Lx);
            if (w == Wrap::Wrapped || w == Wrap::Forced) {
                g.jumps += jump_count(x_before, b2Body_GetPosition(body).x, geo.Lx);
                ++summary_.wraps;
                if (w == Wrap::Forced) ++summary_.forced_wraps;
            }
        }
        const auto pos = b2Body_GetPosition(body);
        const double y = pos.y;
        if (y >= geo.band_bottom && y <= geo.band_top) {
            const b2Vec2 v = b2Body_GetLinearVelocity(body);
            g.traj.v_min = std::min(g.traj.v_min, std::hypot(double(v.x), double(v.y)));
            if (visits_) {
                const double xr = geo.boundary == Boundary::PeriodicX ? reduce_x(pos.x, geo.Lx) : double(pos.x);
                visits_->observe(g.traj.id, age(g), xr, y, v.x, v.y);
            }
        }
        if (shapes_ && shapes_->n_bins() > 0) {
            if (!g.have_prev) {
                g.px = pos.x;
                g.py = y;
                g.have_prev = true;
            }
            if (g.traj.bin_entry < 0 && y < count_line_ && g.py >= count_line_) {
                const double f = (g.py - count_line_) / (g.py - y);   // fraction of the step at which the line is crossed
                g.traj.x_cross = g.px + f * (double(pos.x) - g.px);
                g.traj.t_cross = time() - (1.0 - f) * p_.solver.time_step;
                g.traj.bin_entry = shapes_->bin_of(g.traj.x_cross);
            }
            g.px = pos.x;
            g.py = y;
        }
        for (std::size_t d = 0; d < p_.sample_depths.size(); ++d)
            if (std::isnan(g.traj.dx_depth[d]) && y < geo.band_top - p_.sample_depths[d]) {
                g.traj.dx_depth[d] = pos.x - static_cast<double>(g.jumps) * geo.Lx - g.traj.x_inject;
                g.traj.t_depth[d] = age(g);
            }
        if (y < 0.0) finish(g, false);
    }
    summary_.t_end = time();

    if (!dense_) {
        // Trapped: still inside max_time after injection (all at once without recycling, as before).
        for (auto& g : grains_)
            if (g.alive && summary_.steps - g.step0 >= max_steps_) finish(g, true);
        // Recycling: every freed slot takes the next grain, at the top and at rest.
        for (std::size_t i = 0; i < grains_.size() && next_id_ < p_.n_grains; ++i)
            if (!grains_[i].alive) inject(i);
        return active_ > 0;
    }
    // Dense mode: grains stay until the run ends.
    if (active_ == 0 && next_id_ >= p_.n_grains) {
        end_dense("empty");
        return false;
    }
    if (filling_ && next_id_ >= p_.n_grains && summary_.steps - last_feed_step_ >= settle_steps_) release_gate();
    if (summary_.steps - last_feed_step_ >= max_steps_) {
        end_dense("horizon");
        return false;
    }
    if (filling_) return true;   // the gate is closed: only the horizon can end the run
    if (p_.quiet_window > 0.0 && next_id_ >= p_.n_grains &&
        static_cast<double>(summary_.steps - std::max(last_feed_step_, last_exit_step_)) * p_.solver.time_step >= p_.quiet_window) {
        end_dense("quiet");
        return false;
    }
    if (p_.rest_window > 0.0) {
        const bool none_due = next_id_ >= p_.n_grains || active_ == static_cast<int>(grains_.size());
        bool rest = none_due && active_ > 0;
        for (const auto& g : grains_) {
            if (!rest) break;
            if (!g.alive) continue;
            const b2Vec2 v = b2Body_GetLinearVelocity(g.grain.body);
            rest = std::hypot(double(v.x), double(v.y)) < p_.rest_speed;
        }
        rest_steps_ = rest ? rest_steps_ + 1 : 0;
        if (static_cast<double>(rest_steps_) * p_.solver.time_step >= p_.rest_window) {
            end_dense("rest");
            return false;
        }
    }
    return true;
}

void DiluteRun::begin_contact(std::size_t grain, b2ShapeId other, b2ContactId contact) {
    const Live& g = grains_[grain];
    const Geometry& geo = board_->geometry();
    ContactEpisode c;
    c.grain = g.traj.id;
    c.obstacle = obstacle_index(other);
    c.step_begin = summary_.steps;
    c.x = g.x0 - static_cast<double>(g.jumps0) * geo.Lx;
    c.y = g.y0;
    const b2Pos origin = b2Body_GetPosition(b2Shape_GetBody(other));
    if (b2Shape_GetType(other) == b2_circleShape) {
        const b2Circle circle = b2Shape_GetCircle(other);
        c.rx = g.x0 - (double(origin.x) + double(circle.center.x));
        c.ry = g.y0 - (double(origin.y) + double(circle.center.y));
    } else {
        c.rx = g.x0 - double(origin.x);  // walls are vertical segments at their body's abscissa
        c.ry = 0.0;
    }
    c.vx_in = g.vx0;
    c.vy_in = g.vy0;
    c.w_in = g.w0;
    open_[{grain, other.index1}] = {c, contact};
}

void DiluteRun::end_contact(std::size_t grain, b2ShapeId other) {
    const auto it = open_.find({grain, other.index1});
    if (it == open_.end()) return;
    ContactEpisode c = it->second.c;
    open_.erase(it);
    const b2BodyId body = grains_[grain].grain.body;
    const b2Vec2 v = b2Body_GetLinearVelocity(body);
    c.step_end = summary_.steps;
    c.vx_out = v.x;
    c.vy_out = v.y;
    c.w_out = b2Body_GetAngularVelocity(body);
    c.complete = true;
    collisions_.push_back(c);
}

void DiluteRun::close_contacts(std::size_t grain) {
    for (auto it = open_.lower_bound({grain, std::numeric_limits<std::int32_t>::min()});
         it != open_.end() && it->first.first == grain;) {
        ContactEpisode c = it->second.c;
        const b2BodyId body = grains_[grain].grain.body;
        const b2Vec2 v = b2Body_GetLinearVelocity(body);
        c.step_end = summary_.steps;
        c.vx_out = v.x;
        c.vy_out = v.y;
        c.w_out = b2Body_GetAngularVelocity(body);
        collisions_.push_back(c);
        it = open_.erase(it);
    }
}

void DiluteRun::accumulate_contacts() {
    for (auto& [key, o] : open_) {
        if (!b2Contact_IsValid(o.contact)) continue;
        const b2ContactData data = b2Contact_GetData(o.contact);
        for (int i = 0; i < data.manifold.pointCount; ++i) {
            o.c.impulse += data.manifold.points[i].totalNormalImpulse;
            o.c.sep_min = std::min(o.c.sep_min, double(data.manifold.points[i].separation));
        }
    }
}

RunSummary DiluteRun::run(const std::function<void(const DiluteRun&)>& on_step) {
    while (step())
        if (on_step) on_step(*this);
    if (on_step) on_step(*this);
    return summary_;
}

void DiluteRun::write_frame(const std::string& path) const {
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write frame", path));
    const Geometry& geo = board_->geometry();
    out << std::format("# t = {:.6f}, step {}, grains inside {}\n", time(), summary_.steps, active_);
    // Lines (nv = 2, negative id): absorbing line, band limits, x edges.
    const auto line = [&](int id, double x1, double y1, double x2, double y2) {
        out << std::format("{} 2 {:.6f} {:.6f} {:.6f} {:.6f}\n", id, x1, y1, x2, y2);
    };
    line(-1, 0.0, 0.0, geo.Lx, 0.0);
    line(-2, 0.0, geo.band_bottom, geo.Lx, geo.band_bottom);
    line(-3, 0.0, geo.band_top, geo.Lx, geo.band_top);
    line(-4, 0.0, 0.0, 0.0, geo.top);
    line(-5, geo.Lx, 0.0, geo.Lx, geo.top);
    int id = 1;
    for (const auto& q : obs_.points)
        out << std::format("{} 1 {:.6f} {:.6f} {:.6f} 7\n", id++, q.x, q.y + geo.band_bottom, obs_.R);
    const bool periodic = geo.boundary == Boundary::PeriodicX;
    for (const auto& g : grains_) {
        if (!g.alive) continue;
        const auto pos = b2Body_GetPosition(g.grain.body);
        const double x = periodic ? reduce_x(pos.x, geo.Lx) : double(pos.x);
        const int gid = 100000 + g.traj.id;
        const double rad = g.grain.radius;
        out << std::format("{} 1 {:.6f} {:.6f} {:.6f} {}\n", gid, x, double(pos.y), rad, 1 + g.grain.species);
        if (periodic && x < rad)
            out << std::format("{} 1 {:.6f} {:.6f} {:.6f} {}\n", gid, x + geo.Lx, double(pos.y), rad, 1 + g.grain.species);
        if (periodic && x > geo.Lx - rad)
            out << std::format("{} 1 {:.6f} {:.6f} {:.6f} {}\n", gid, x - geo.Lx, double(pos.y), rad, 1 + g.grain.species);
    }
}

void write_trajectories(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                        const std::string& provenance) {
    const RunSummary& s = run.summary();
    std::string header = provenance;
    header += std::format("# obstacle_file: {}\n# obstacle_sha256_body: {}\n", obs.source, obs.sha256_body);
    // Dense mode: n_grains is the number fed (the rows of the file); n_grains_requested the number asked for.
    header += std::format("# seed: {}\n# n_grains: {}\n# exited: {}\n# trapped: {}\n# steps: {}\n# t_end: {}\n",
                          p.seed, run.trajectories().size(), s.exited, s.trapped, s.steps, format_double(s.t_end));
    header += std::format("# wraps: {}\n# forced_wraps: {}\n", s.wraps, s.forced_wraps);
    header += shapes_header(run, p);
    if (p.mode == Mode::Dense)
        header += std::format("# mode: dense\n# feed_rate: {}\n# n_grains_requested: {}\n# fed: {}\n# feed_rejected: {}\n# feed_blocked_steps: {}\n"
                              "# max_feed_credit: {}\n# stop: {}\n",
                              format_double(*p.feed_rate), p.n_grains, s.fed, s.feed_rejected, s.feed_blocked,
                              format_double(s.max_feed_credit), s.stop);
    if (!p.species_diameter.empty()) {
        // The species of grain i follows from its id (species.hpp): the list is all the analysis needs.
        const auto list = [](const std::vector<double>& v) {
            std::string l;
            for (const double x : v) l += (l.empty() ? "" : " ") + format_double(x);
            return l;
        };
        header += std::format("# species_diameter: {}\n# species_mass: {}\n# species_fraction: {}\n", list(p.species_diameter),
                              list(p.species_mass), list(p.species_fraction));
    }
    std::vector<TrajectoryRow> rows;
    rows.reserve(run.trajectories().size());
    for (const auto& t : run.trajectories())
        rows.push_back({t.id, t.x_inject, t.x_exit, t.dx, t.t_exit, t.hits, t.v_min, t.trapped, t.dx_depth, t.t_depth});
    write_trajectory_file(path, p.output.trajectory_format, header, p.sample_depths, rows);
}

void write_state(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                 const std::string& provenance) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the state file", path));
    const RunSummary& s = run.summary();
    out << provenance;
    out << std::format("# obstacle_file: {}\n# obstacle_sha256_body: {}\n", obs.source, obs.sha256_body);
    out << std::format("# seed: {}\n# mode: {}\n# grains: {}\n# t_end: {}\n", p.seed, to_string(p.mode), run.trajectories().size(),
                       format_double(s.t_end));
    if (p.mode == Mode::Dense) out << std::format("# stop: {}\n", s.stop);
    out << shapes_header(run, p);
    out << "# x, y, vx, vy: at exit, or at the end of the run (dense) or when trapped (dilute); x in [0, Lx)\n";
    out << "# columns: id species t_inject trapped x y vx vy\n";
    std::vector<const Trajectory*> rows;
    for (const auto& t : run.trajectories()) rows.push_back(&t);
    std::sort(rows.begin(), rows.end(), [](const Trajectory* a, const Trajectory* b) { return a->id < b->id; });
    const auto num = [](double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); };
    for (const Trajectory* t : rows)
        out << std::format("{} {} {} {} {} {} {} {}\n", t->id, t->species, num(t->t_inject), t->trapped ? 1 : 0, num(t->x_exit),
                           num(t->y_end), num(t->vx_end), num(t->vy_end));
}

void write_bins(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs, const std::string& provenance) {
    const StaticShapes* sh = run.shapes();
    if (!sh || sh->n_bins() == 0) throw std::runtime_error("write_bins: the run has no bins (shapes file with bin_edges and count_line_y)");
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the bins file", path));
    const RunSummary& s = run.summary();
    out << provenance;
    out << std::format("# obstacle_file: {}\n# obstacle_sha256_body: {}\n", obs.source, obs.sha256_body);
    out << std::format("# seed: {}\n# mode: {}\n# grains: {}\n# t_end: {}\n", p.seed, to_string(p.mode), run.trajectories().size(), format_double(s.t_end));
    if (p.mode == Mode::Dense) out << std::format("# stop: {}\n", s.stop);
    out << shapes_header(run, p);
    std::string edges;
    for (const double e : sh->bin_edges) edges += (edges.empty() ? "" : " ") + format_double(e);
    out << std::format("# bins: {}\n# bin_edges: {}\n# count_line_y: {} (frame of the obstacle file; world {})\n", sh->n_bins(), edges,
                       format_double(*sh->count_line_y), format_double(*sh->count_line_y + run.board().geometry().band_bottom));
    out << "# bin_entry: bin (0-based, from the left) of the abscissa at which the centre first crossed the counting line downwards, -1 if never\n";
    out << "# bin_rest: bin of the final abscissa if the grain ends below the counting line, -1 if it ends above it\n";
    out << "# columns: id bin_entry x_cross t_cross bin_rest x_rest y_rest trapped\n";
    std::vector<const Trajectory*> rows;
    for (const auto& t : run.trajectories()) rows.push_back(&t);
    std::sort(rows.begin(), rows.end(), [](const Trajectory* a, const Trajectory* b) { return a->id < b->id; });
    const double line_world = *sh->count_line_y + run.board().geometry().band_bottom;
    const auto num = [](double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); };
    for (const Trajectory* t : rows) {
        const int rest = t->y_end < line_world ? sh->bin_of(t->x_exit) : -1;
        out << std::format("{} {} {} {} {} {} {} {}\n", t->id, t->bin_entry, num(t->x_cross), num(t->t_cross), rest, num(t->x_exit), num(t->y_end),
                           t->trapped ? 1 : 0);
    }
}

void write_trap_visits(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                       const std::string& provenance) {
    const TrapVisitRecorder* rec = run.trap_visits();
    if (!rec) throw std::runtime_error("write_trap_visits: the run did not record trap visits");
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the trap file", path));
    out << provenance;
    out << std::format("# obstacle_file: {}\n# obstacle_sha256_body: {}\n", obs.source, obs.sha256_body);
    out << std::format("# seed: {}\n# n_grains: {}\n# trap_radius: {}\n# band_bottom: {}\n# sites: {}\n# visits: {}\n",
                       p.seed, p.n_grains, format_double(rec->radius()), format_double(run.board().geometry().band_bottom),
                       rec->sites().size(), rec->visits().size());
    out << "# site_columns: site x y\n";
    const auto num = [](double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); };
    for (std::size_t i = 0; i < rec->sites().size(); ++i)
        out << std::format("# site {} {} {}\n", i, num(rec->sites()[i].x), num(rec->sites()[i].y));
    out << "# columns: grain site t_in dx dy vx vy t_out captured\n";
    for (const auto& v : rec->visits())
        out << std::format("{} {} {} {} {} {} {} {} {}\n", v.grain, v.site, num(v.t_in), num(v.dx), num(v.dy), num(v.vx),
                           num(v.vy), num(v.t_out), v.captured ? 1 : 0);
}

void write_collisions(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                      const std::string& provenance) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the collision file", path));
    out << provenance;
    out << std::format("# obstacle_file: {}\n# obstacle_sha256_body: {}\n", obs.source, obs.sha256_body);
    out << std::format("# seed: {}\n# n_grains: {}\n# time_step: {}\n# collisions: {}\n", p.seed, p.n_grains,
                       format_double(p.solver.time_step), run.collisions().size());
    out << "# columns: grain obstacle step_begin step_end x y rx ry vx_in vy_in w_in vx_out vy_out w_out impulse "
           "sep_min complete\n";
    const auto num = [](double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); };
    for (const auto& c : run.collisions())
        out << std::format("{} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}\n", c.grain, c.obstacle, c.step_begin,
                           c.step_end, num(c.x), num(c.y), num(c.rx), num(c.ry), num(c.vx_in), num(c.vy_in),
                           num(c.w_in), num(c.vx_out), num(c.vy_out), num(c.w_out), num(c.impulse), num(c.sep_min),
                           c.complete ? 1 : 0);
}

}  // namespace hg
