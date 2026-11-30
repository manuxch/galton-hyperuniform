#include "event_driven.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <stdexcept>

#include "text.hpp"

namespace hg {

namespace {

constexpr double k_inf = std::numeric_limits<double>::infinity();
constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();
constexpr long long k_max_events = 100'000'000;  // per grain: a guard against an endless loop

/// sum_k c[k] t^k, degree n.
double peval(const double* c, int n, double t) {
    double r = c[n];
    for (int k = n - 1; k >= 0; --k) r = r * t + c[k];
    return r;
}

/// Root of a polynomial with a sign change in [lo, hi], by bisection to the last bit. Keeps the
/// end with the sign of f(lo) at lo; returns the other end.
double bisect(const double* c, int n, double lo, double hi) {
    const bool lo_positive = peval(c, n, lo) > 0.0;
    for (int i = 0; i < 200; ++i) {
        const double m = 0.5 * (lo + hi);
        if (!(m > lo && m < hi)) break;
        if ((peval(c, n, m) > 0.0) == lo_positive) lo = m;
        else hi = m;
    }
    return hi;
}

/// Simple real roots of a polynomial of degree n >= 1 inside (a, b), sorted: the critical points
/// (roots of the derivative) split (a, b) into monotone pieces, each with at most one root.
void real_roots(const double* c, int n, double a, double b, std::vector<double>& out) {
    if (n == 1) {
        if (c[1] != 0.0) {
            const double r = -c[0] / c[1];
            if (r > a && r < b) out.push_back(r);
        }
        return;
    }
    double d[4];
    for (int k = 0; k < n; ++k) d[k] = (k + 1) * c[k + 1];
    std::vector<double> crit;
    real_roots(d, n - 1, a, b, crit);
    double l = a, fl = peval(c, n, a);
    for (std::size_t i = 0; i <= crit.size(); ++i) {
        const double r = i < crit.size() ? crit[i] : b;
        const double fr = peval(c, n, r);
        if ((fl < 0.0 && fr > 0.0) || (fl > 0.0 && fr < 0.0)) out.push_back(bisect(c, n, l, r));
        l = r;
        fl = fr;
    }
}

long floor_div(long i, long n) { return i >= 0 ? i / n : -((-i + n - 1) / n); }

std::string num(double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); }

}  // namespace

double first_entry(const std::array<double, 5>& c, double a, double b) {
    if (!(b > a)) return k_inf;
    const double d[4] = {c[1], 2.0 * c[2], 3.0 * c[3], 4.0 * c[4]};
    std::vector<double> crit;
    real_roots(d, 3, a, b, crit);
    double l = a, fl = peval(c.data(), 4, a);
    for (std::size_t i = 0; i <= crit.size(); ++i) {
        const double r = i < crit.size() ? crit[i] : b;
        const double fr = peval(c.data(), 4, r);
        if (fl > 0.0 && fr <= 0.0) return bisect(c.data(), 4, l, r);
        l = r;
        fl = fr;
    }
    return k_inf;
}

SlideEnd slide_on_circle(double s, double phi0, double u0) {
    const auto normal = [s](double phi, double w) { return std::cos(phi) - s * w * w; };
    if (normal(phi0, u0 / s) <= 0.0) return {phi0, u0, 0.0};
    // Where it leaves, from energy: u^2 = u0^2 + 2 s (cos phi0 - cos phi) and cos phi = u^2 / s.
    const double cos_d = (u0 * u0 / s + 2.0 * std::cos(phi0)) / 3.0;
    const double dt = 1e-4 * std::sqrt(s);
    const auto acc = [s](double phi) { return std::sin(phi) / s; };
    double phi = phi0, w = u0 / s, t = 0.0, n_old = normal(phi0, w);
    while (t < 1e3) {
        // RK4 on (phi, w), phi'' = sin(phi) / s.
        const double k1p = w, k1w = acc(phi);
        const double k2p = w + 0.5 * dt * k1w, k2w = acc(phi + 0.5 * dt * k1p);
        const double k3p = w + 0.5 * dt * k2w, k3w = acc(phi + 0.5 * dt * k2p);
        const double k4p = w + dt * k3w, k4w = acc(phi + dt * k3p);
        const double phi_n = phi + dt / 6.0 * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        const double w_n = w + dt / 6.0 * (k1w + 2.0 * k2w + 2.0 * k3w + k4w);
        const double n_new = normal(phi_n, w_n);
        if (n_new <= 0.0) {
            const double side = phi_n >= 0.0 ? 1.0 : -1.0;
            const double phi_d = side * std::acos(std::clamp(cos_d, -1.0, 1.0));
            const double u2 = std::max(0.0, u0 * u0 + 2.0 * s * (std::cos(phi0) - std::cos(phi_d)));
            return {phi_d, (w_n >= 0.0 ? 1.0 : -1.0) * std::sqrt(u2), t + dt * n_old / (n_old - n_new)};
        }
        phi = phi_n;
        w = w_n;
        n_old = n_new;
        t += dt;
    }
    return {phi, s * w, t};
}

EventBoard::EventBoard(const Params& p, const Obstacles& obs) : p_(p) {
    if (obs.boundary != Boundary::PeriodicX)
        throw std::runtime_error("the event-driven model supports periodic_x obstacle files only");
    if (p.mode != Mode::Dilute) throw std::runtime_error("the event-driven model has the dilute mode only");
    const double a = obs.spacing();
    Lx_ = obs.Lx;
    band_bottom_ = p.exit_zone * a;
    band_top_ = band_bottom_ + obs.Ly;
    if (p.entry_zone * a < 1.0)
        throw std::runtime_error(std::format("entry_zone * a = {} is shorter than one grain diameter", p.entry_zone * a));
    y_inject_ = band_top_ + p.entry_zone * a - 0.5;
    sigma_ = obs.R + 0.5;
    const double h = 2.0 * sigma_;
    nx_ = std::max(1, static_cast<int>(std::floor(Lx_ / h)));
    ny_ = std::max(1, static_cast<int>(std::ceil(obs.Ly / h)));
    hx_ = Lx_ / nx_;
    hy_ = obs.Ly / ny_;
    cells_.assign(static_cast<std::size_t>(nx_ * ny_), {});
    centres_.reserve(obs.points.size());
    for (std::size_t k = 0; k < obs.points.size(); ++k) {
        const Point& q = obs.points[k];
        centres_.push_back({q.x, q.y + band_bottom_});
        const int ix = std::clamp(static_cast<int>(std::floor(q.x / hx_)), 0, nx_ - 1);
        const int iy = std::clamp(static_cast<int>(std::floor(q.y / hy_)), 0, ny_ - 1);
        cells_[static_cast<std::size_t>(ix + nx_ * iy)].push_back(static_cast<int>(k));
    }
}

TrajectoryRow EventBoard::run_grain(int id, double x0, double y0, const EventModel& m,
                                    std::vector<EventCollision>* log, EventSummary& s) const {
    TrajectoryRow r;
    r.id = id;
    r.x_inject = x0;
    r.v_min = k_inf;
    const std::size_t nd = p_.sample_depths.size();
    r.dx_depth.assign(nd, k_nan);
    r.t_depth.assign(nd, k_nan);
    double x = x0, y = y0, vx = 0.0, vy = 0.0, t = 0.0;
    const double h = std::min(hx_, hy_);
    const double s2 = sigma_ * sigma_;
    const auto in_band = [&](double yy) { return yy >= band_bottom_ && yy <= band_top_; };
    const auto finish = [&](double xe, double te, bool trapped) {
        r.dx = xe - x0;
        double xr = std::fmod(xe, Lx_);
        if (xr < 0.0) xr += Lx_;
        r.x_exit = xr;
        r.trapped = trapped;
        r.t_exit = trapped ? k_nan : te;
        if (trapped) ++s.trapped;
        else ++s.exited;
        s.t_end = std::max(s.t_end, trapped ? p_.max_time : te);
        if (std::isinf(r.v_min)) r.v_min = k_nan;
    };
    // Depths not reached yet whose level lies at or above yy: recorded at (xx, tt).
    const auto record_passed = [&](double yy, double xx, double tt) {
        for (std::size_t k = 0; k < nd; ++k)
            if (std::isnan(r.dx_depth[k]) && yy < band_top_ - p_.sample_depths[k]) {
                r.dx_depth[k] = xx - x0;
                r.t_depth[k] = tt;
            }
    };

    for (long long events = 0;; ++events) {
        if (events > k_max_events) throw std::runtime_error(std::format("grain {}: too many events", id));
        if (t >= p_.max_time) {
            finish(x, t, true);
            return r;
        }
        const double v = std::hypot(vx, vy);
        const double dtw = std::min(std::sqrt(v * v + 2.0 * h) - v, p_.max_time - t);

        // Earliest entry into a contact circle within the window.
        double t_hit = k_inf, cx = 0.0, cy = 0.0;
        int k_hit = -1;
        std::vector<std::array<double, 5>>& cand = cand_;
        cand.clear();
        const double y_end = y + vy * dtw - 0.5 * dtw * dtw;
        double ylo = std::min(y, y_end), yhi = std::max(y, y_end);
        if (vy > 0.0 && vy < dtw) yhi = std::max(yhi, y + 0.5 * vy * vy);
        ylo -= sigma_;
        yhi += sigma_;
        if (yhi >= band_bottom_ && ylo <= band_top_) {
            const double xlo = std::min(x, x + vx * dtw) - sigma_, xhi = std::max(x, x + vx * dtw) + sigma_;
            const int iy0 = std::max(0, static_cast<int>(std::floor((ylo - band_bottom_) / hy_)));
            const int iy1 = std::min(ny_ - 1, static_cast<int>(std::floor((yhi - band_bottom_) / hy_)));
            const long ix0 = static_cast<long>(std::floor(xlo / hx_)), ix1 = static_cast<long>(std::floor(xhi / hx_));
            for (int iy = iy0; iy <= iy1; ++iy)
                for (long ix = ix0; ix <= ix1; ++ix) {
                    const long wrap = floor_div(ix, nx_);
                    const long cell = ix - wrap * nx_;
                    const double shift = static_cast<double>(wrap) * Lx_;
                    for (const int k : cells_[static_cast<std::size_t>(cell + nx_ * iy)]) {
                        const double ox = centres_[static_cast<std::size_t>(k)].x + shift;
                        const double oy = centres_[static_cast<std::size_t>(k)].y;
                        const double qx = x - ox, qy = y - oy;
                        const std::array<double, 5> c{qx * qx + qy * qy - s2, 2.0 * (qx * vx + qy * vy),
                                                      vx * vx + vy * vy - qy, -vy, 0.25};
                        cand.push_back(c);
                        const double th = first_entry(c, 0.0, std::min(dtw, t_hit));
                        if (th < t_hit) {
                            t_hit = th;
                            k_hit = k;
                            cx = ox;
                            cy = oy;
                        }
                    }
                }
        }
        const double t_end = std::min(t_hit, dtw);
        // Self-check: the flight must not end inside an obstacle (a missed collision).
        for (const auto& c : cand)
            if (peval(c.data(), 4, t_end) < -1e-9) {
                ++s.overlaps;
                break;
            }

        // Sample depths and exit crossed before the end of the flight: exact crossing times.
        for (std::size_t k = 0; k < nd; ++k) {
            if (!std::isnan(r.dx_depth[k])) continue;
            const double level = band_top_ - p_.sample_depths[k];
            if (y < level) {
                r.dx_depth[k] = x - x0;
                r.t_depth[k] = t;
                continue;
            }
            const double tc = vy + std::sqrt(vy * vy + 2.0 * (y - level));
            if (tc <= t_end) {
                r.dx_depth[k] = x + vx * tc - x0;
                r.t_depth[k] = t + tc;
            }
        }
        if (in_band(y)) r.v_min = std::min(r.v_min, v);
        if (vy > 0.0 && vy < t_end && in_band(y + 0.5 * vy * vy)) r.v_min = std::min(r.v_min, std::abs(vx));
        {
            const double tc = vy + std::sqrt(vy * vy + 2.0 * std::max(0.0, y));
            if (tc <= t_end) {
                finish(x + vx * tc, t + tc, false);
                return r;
            }
        }

        x += vx * t_end;
        y += vy * t_end - 0.5 * t_end * t_end;
        vy -= t_end;
        t += t_end;
        if (k_hit < 0) continue;

        // Collision with obstacle k_hit: put the grain on the contact circle, apply the rule.
        double nx = x - cx, ny = y - cy;
        const double dist = std::hypot(nx, ny);
        nx /= dist;
        ny /= dist;
        x = cx + sigma_ * nx;
        y = cy + sigma_ * ny;
        const double vn = vx * nx + vy * ny;
        if (vn >= 0.0) continue;  // numerically grazing: no impact
        const double vtx = vx - vn * nx, vty = vy - vn * ny;
        EventCollision ec{id, k_hit, t, x, y, x - cx, y - cy, vx, vy, 0.0, 0.0, false};
        ++r.hits;
        ++s.collisions;
        if (-vn < m.v_stick) {
            // Inelastic collapse: keep e_t of the tangential velocity and slide.
            vx = m.e_t * vtx;
            vy = m.e_t * vty;
            const double phi0 = std::atan2(nx, ny);
            const double u0 = vx * ny - vy * nx;  // along (cos phi, -sin phi) = (ny, -nx)
            ec.vx_out = vx;
            ec.vy_out = vy;
            ec.slide = true;
            if (log) log->push_back(ec);
            ++s.slides;
            const SlideEnd se = slide_on_circle(sigma_, phi0, u0);
            t += se.time;
            x = cx + sigma_ * std::sin(se.phi);
            y = cy + sigma_ * std::cos(se.phi);
            vx = se.u * std::cos(se.phi);
            vy = -se.u * std::sin(se.phi);
            record_passed(y, x, t);
            if (in_band(y)) r.v_min = std::min({r.v_min, std::abs(u0), std::abs(se.u)});
            continue;
        }
        vx = -m.e_n * vn * nx + m.e_t * vtx;
        vy = -m.e_n * vn * ny + m.e_t * vty;
        ec.vx_out = vx;
        ec.vy_out = vy;
        if (log) log->push_back(ec);
    }
}

std::vector<double> event_injection_x(const Params& p, double Lx) {
    if (!p.species_injection_x.empty()) throw std::runtime_error("event_galton: species_injection_x is not supported");
    if (p.injection_x && !(*p.injection_x < Lx))
        throw std::runtime_error(std::format("injection_x = {} is outside [0, Lx = {})", *p.injection_x, Lx));
    if (p.injection_x && !(2.0 * p.injection_spread < Lx))
        throw std::runtime_error(std::format("injection_spread = {} is not below Lx / 2 = {}", p.injection_spread, Lx / 2));
    Rng rng(p.seed);
    std::vector<double> xs;
    xs.reserve(static_cast<std::size_t>(p.n_grains));
    for (int i = 0; i < p.n_grains; ++i) {
        for (;;) {
            double x;
            if (p.injection_x) {
                x = std::fmod(*p.injection_x + rng.uniform(-p.injection_spread, p.injection_spread), Lx);
                if (x < 0.0) x += Lx;
            } else {
                x = rng.uniform(0.0, Lx);
            }
            if (x < Lx) {
                xs.push_back(x);
                break;
            }
        }
    }
    return xs;
}

EventRun run_event_driven(const Params& p, const Obstacles& obs, const EventModel& m, bool log_collisions) {
    const EventBoard board(p, obs);
    EventRun run;
    const auto xs = event_injection_x(p, obs.Lx);
    run.trajectories.reserve(xs.size());
    for (std::size_t i = 0; i < xs.size(); ++i)
        run.trajectories.push_back(board.run_grain(static_cast<int>(i), xs[i], board.y_inject(), m,
                                                   log_collisions ? &run.collisions : nullptr, run.summary));
    return run;
}

namespace {

std::string model_header(const EventModel& m, const Params& p, const Obstacles& obs, const EventSummary& s) {
    return std::format(
        "# model: event-driven, no rotation (Bruno et al. 2003)\n# e_n: {}\n# e_t: {}\n# v_stick: {}\n"
        "# obstacle_file: {}\n# obstacle_sha256_body: {}\n# seed: {}\n# n_grains: {}\n# exited: {}\n"
        "# trapped: {}\n# collisions: {}\n# slides: {}\n# overlaps: {}\n# t_end: {}\n",
        format_double(m.e_n), format_double(m.e_t), format_double(m.v_stick), obs.source, obs.sha256_body, p.seed,
        p.n_grains, s.exited, s.trapped, s.collisions, s.slides, s.overlaps, format_double(s.t_end));
}

}  // namespace

void write_event_trajectories(const std::string& path, const EventRun& run, const Params& p, const Obstacles& obs,
                              const EventModel& m, const std::string& provenance) {
    write_trajectory_file(path, p.output.trajectory_format, provenance + model_header(m, p, obs, run.summary),
                          p.sample_depths, run.trajectories);
}

void write_event_collisions(const std::string& path, const EventRun& run, const Params& p, const Obstacles& obs,
                            const EventModel& m, const std::string& provenance) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write the collision file", path));
    out << provenance << model_header(m, p, obs, run.summary);
    out << std::format("# time_step: {}\n", format_double(p.solver.time_step));
    out << "# columns: grain obstacle step_begin step_end x y rx ry vx_in vy_in w_in vx_out vy_out w_out impulse "
           "sep_min complete\n";
    for (const auto& c : run.collisions) {
        const double step = c.t / p.solver.time_step;
        const double r = std::hypot(c.rx, c.ry);
        const double vn = (c.vx_in * c.rx + c.vy_in * c.ry) / r;
        const double impulse = (c.slide ? 1.0 : 1.0 + m.e_n) * std::abs(vn);
        out << std::format("{} {} {:.12g} {:.12g} {} {} {} {} {} {} 0 {} {} 0 {} 0 1\n", c.grain, c.obstacle, step, step,
                           num(c.x), num(c.y), num(c.rx), num(c.ry), num(c.vx_in), num(c.vy_in), num(c.vx_out),
                           num(c.vy_out), num(impulse));
    }
}

}  // namespace hg
