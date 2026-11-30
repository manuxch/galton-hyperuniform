#include "array_structure.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "random.hpp"

namespace hg {

namespace {

/// Uniform grid of cells over the box, for neighbour searches.
class CellList {
public:
    CellList(const std::vector<Point>& p, const Box& b, double cell) : p_(p), b_(b) {
        nx_ = std::max(1, static_cast<int>(b.Lx / cell));
        ny_ = std::max(1, static_cast<int>(b.Ly / cell));
        hx_ = b.Lx / nx_;
        hy_ = b.Ly / ny_;
        start_.assign(static_cast<std::size_t>(nx_ * ny_) + 1, 0);
        std::vector<int> cell_of(p.size());
        for (std::size_t k = 0; k < p.size(); ++k) {
            cell_of[k] = index(cx(p[k].x), cy(p[k].y));
            ++start_[static_cast<std::size_t>(cell_of[k]) + 1];
        }
        for (std::size_t c = 1; c < start_.size(); ++c) start_[c] += start_[c - 1];
        items_.resize(p.size());
        std::vector<std::size_t> fill(start_.begin(), start_.end() - 1);
        for (std::size_t k = 0; k < p.size(); ++k) items_[fill[static_cast<std::size_t>(cell_of[k])]++] = k;
    }

    /// Calls fn(k, dx, dy, r2) for every point within r of (x, y), dx, dy the minimum-image vector.
    template <class F>
    void within(double x, double y, double r, F&& fn) const {
        const int sx = static_cast<int>(std::ceil(r / hx_)), sy = static_cast<int>(std::ceil(r / hy_));
        const int x0 = cx(x), y0 = cy(y);
        std::vector<int> xs, ys;
        if (b_.periodic_x && 2 * sx + 1 >= nx_) {
            for (int i = 0; i < nx_; ++i) xs.push_back(i);
        } else {
            for (int i = x0 - sx; i <= x0 + sx; ++i)
                if (b_.periodic_x) xs.push_back(((i % nx_) + nx_) % nx_);
                else if (i >= 0 && i < nx_) xs.push_back(i);
        }
        if (b_.periodic_y && 2 * sy + 1 >= ny_) {
            for (int j = 0; j < ny_; ++j) ys.push_back(j);
        } else {
            for (int j = y0 - sy; j <= y0 + sy; ++j)
                if (b_.periodic_y) ys.push_back(((j % ny_) + ny_) % ny_);
                else if (j >= 0 && j < ny_) ys.push_back(j);
        }
        const double r2max = r * r;
        for (const int i : xs)
            for (const int j : ys) {
                const auto c = static_cast<std::size_t>(index(i, j));
                for (std::size_t s = start_[c]; s < start_[c + 1]; ++s) {
                    const std::size_t k = items_[s];
                    double dx = p_[k].x - x, dy = p_[k].y - y;
                    if (b_.periodic_x) dx -= b_.Lx * std::round(dx / b_.Lx);
                    if (b_.periodic_y) dy -= b_.Ly * std::round(dy / b_.Ly);
                    const double r2 = dx * dx + dy * dy;
                    if (r2 <= r2max) fn(k, dx, dy, r2);
                }
            }
    }

    /// Distance to the nearest point other than `skip` (+inf if there is none).
    [[nodiscard]] double nearest(double x, double y, std::size_t skip) const {
        // Farthest a minimum-image displacement can reach; the cell scan visits each cell once.
        const double limit = std::hypot(b_.periodic_x ? 0.5 * b_.Lx : b_.Lx, b_.periodic_y ? 0.5 * b_.Ly : b_.Ly) + 1.0;
        double best = std::numeric_limits<double>::infinity();
        for (double r = std::max(hx_, hy_);; r *= 2) {
            const double rr = std::min(r, limit);
            within(x, y, rr, [&](std::size_t k, double, double, double r2) {
                if (k != skip) best = std::min(best, r2);
            });
            if (best <= rr * rr || rr >= limit) break;
        }
        return std::sqrt(best);
    }

private:
    int cx(double x) const { return std::clamp(static_cast<int>(std::floor(x / hx_)), 0, nx_ - 1); }
    int cy(double y) const { return std::clamp(static_cast<int>(std::floor(y / hy_)), 0, ny_ - 1); }
    int index(int i, int j) const { return j * nx_ + i; }

    const std::vector<Point>& p_;
    Box b_;
    int nx_ = 1, ny_ = 1;
    double hx_ = 1, hy_ = 1;
    std::vector<std::size_t> start_, items_;
};

void check_radius(const Box& b, double r, const char* what) {
    if (!(r > 0)) throw std::invalid_argument(std::string(what) + ": radius must be positive");
    if ((b.periodic_x && !(2 * r < b.Lx)) || (b.periodic_y && !(2 * r < b.Ly)))
        throw std::invalid_argument(std::string(what) + ": radius must be below half the periodic box");
}

double cell_for(const Box& b, std::size_t n, double r) {
    // About two points per cell, but never smaller than the search radius allows cheaply.
    const double typical = std::sqrt(2.0 * b.Lx * b.Ly / static_cast<double>(std::max<std::size_t>(n, 1)));
    return std::max(typical, r);
}

double reduce(double x, double L) {
    x -= L * std::floor(x / L);
    return x < L ? x : 0.0;
}

}  // namespace

Box dynamic_box(const Obstacles& o) {
    return Box{o.Lx, o.Ly, o.boundary == Boundary::PeriodicX, false};
}

std::vector<double> nearest_distances(const std::vector<Point>& p, const Box& b) {
    const CellList cl(p, b, cell_for(b, p.size(), 0.0));
    std::vector<double> d(p.size());
    for (std::size_t k = 0; k < p.size(); ++k) d[k] = cl.nearest(p[k].x, p[k].y, k);
    return d;
}

std::vector<ClosePair> close_pairs(const std::vector<Point>& p, const Box& b, double r_max) {
    check_radius(b, r_max, "close_pairs");
    const CellList cl(p, b, cell_for(b, p.size(), r_max));
    std::vector<ClosePair> out;
    for (std::size_t i = 0; i < p.size(); ++i)
        cl.within(p[i].x, p[i].y, r_max, [&](std::size_t j, double dx, double dy, double r2) {
            if (j > i && r2 < r_max * r_max) out.push_back({i, j, std::sqrt(r2), dx, dy});
        });
    std::sort(out.begin(), out.end(), [](const ClosePair& a, const ClosePair& c) {
        return a.i != c.i ? a.i < c.i : a.j < c.j;
    });
    return out;
}

std::vector<VTrap> v_traps(const std::vector<Point>& p, const Box& b, double R, double dg) {
    if (!(R > 0) || !(dg > 0)) throw std::invalid_argument("v_traps: R and the grain diameter must be positive");
    const double rho = R + 0.5 * dg;  // obstacle centre to grain centre at contact
    const auto pairs = close_pairs(p, b, 2.0 * R + dg);
    const CellList cl(p, b, cell_for(b, p.size(), rho));
    std::vector<VTrap> out;
    for (const auto& c : pairs) {
        if (!(c.distance > 0)) continue;
        const double h = std::sqrt(rho * rho - 0.25 * c.distance * c.distance);
        double nx = -c.dy / c.distance, ny = c.dx / c.distance;  // unit normal to the pair
        if (ny < 0) nx = -nx, ny = -ny;
        if (!(ny > 0)) continue;  // one obstacle exactly above the other: no upper rest point
        const double gx = p[c.i].x + 0.5 * c.dx + h * nx, gy = p[c.i].y + 0.5 * c.dy + h * ny;
        const double xa = p[c.i].x, xb = p[c.i].x + c.dx;  // same (unwrapped) frame as gx
        if (!(gx > std::min(xa, xb) && gx < std::max(xa, xb))) continue;
        bool blocked = false;
        const double lim2 = rho * rho * (1 - 1e-12);
        const double gxr = b.periodic_x ? reduce(gx, b.Lx) : gx;
        cl.within(gxr, gy, rho, [&](std::size_t k, double, double, double r2) {
            if (k != c.i && k != c.j && r2 < lim2) blocked = true;
        });
        if (!blocked) out.push_back({c.i, c.j, Point{gxr, gy}});
    }
    return out;
}

std::vector<double> void_distances(const std::vector<Point>& p, const Box& b, int n, std::uint64_t seed,
                                   double margin) {
    if (n < 1) throw std::invalid_argument("void_distances: need at least one sample");
    const double mx = b.periodic_x ? 0.0 : margin, my = b.periodic_y ? 0.0 : margin;
    if (!(margin >= 0) || !(2 * mx < b.Lx) || !(2 * my < b.Ly))
        throw std::invalid_argument("void_distances: the margin leaves no room");
    const CellList cl(p, b, cell_for(b, p.size(), 0.0));
    Rng rng(seed);
    std::vector<double> d(static_cast<std::size_t>(n));
    for (auto& v : d) {
        const double x = rng.uniform(mx, b.Lx - mx), y = rng.uniform(my, b.Ly - my);
        v = cl.nearest(x, y, p.size());
    }
    std::sort(d.begin(), d.end());
    return d;
}

std::vector<WindowCount> number_variance(const std::vector<Point>& p, const Box& b, const std::vector<double>& radii,
                                         int windows, std::uint64_t seed) {
    if (windows < 2) throw std::invalid_argument("number_variance: need at least two windows");
    std::vector<WindowCount> out;
    Rng rng(seed);
    for (const double r : radii) {
        check_radius(b, r, "number_variance");
        if ((!b.periodic_x && !(2 * r < b.Lx)) || (!b.periodic_y && !(2 * r < b.Ly))) continue;
        const CellList cl(p, b, cell_for(b, p.size(), r));
        double sum = 0, sum2 = 0;
        for (int w = 0; w < windows; ++w) {
            const double x = b.periodic_x ? rng.uniform(0.0, b.Lx) : rng.uniform(r, b.Lx - r);
            const double y = b.periodic_y ? rng.uniform(0.0, b.Ly) : rng.uniform(r, b.Ly - r);
            long n = 0;
            cl.within(x, y, r, [&](std::size_t, double, double, double) { ++n; });
            sum += static_cast<double>(n);
            sum2 += static_cast<double>(n) * static_cast<double>(n);
        }
        const double m = sum / windows;
        out.push_back({r, m, (sum2 - windows * m * m) / (windows - 1), windows});
    }
    return out;
}

std::vector<GrBin> pair_correlation(const std::vector<Point>& p, const Box& b, double r_max, double dr) {
    check_radius(b, r_max, "pair_correlation");
    if (!(dr > 0) || !(dr < r_max)) throw std::invalid_argument("pair_correlation: need 0 < dr < r_max");
    const auto nb = static_cast<std::size_t>(std::floor(r_max / dr));
    std::vector<long> count(nb, 0);
    const CellList cl(p, b, cell_for(b, p.size(), r_max));
    long refs = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        if (!b.periodic_x && (p[i].x < r_max || p[i].x > b.Lx - r_max)) continue;
        if (!b.periodic_y && (p[i].y < r_max || p[i].y > b.Ly - r_max)) continue;
        ++refs;
        cl.within(p[i].x, p[i].y, r_max, [&](std::size_t j, double, double, double r2) {
            if (j == i) return;
            const auto k = static_cast<std::size_t>(std::sqrt(r2) / dr);
            if (k < nb) ++count[k];
        });
    }
    const double rho = static_cast<double>(p.size()) / (b.Lx * b.Ly);
    std::vector<GrBin> out(nb);
    for (std::size_t k = 0; k < nb; ++k) {
        const double r0 = static_cast<double>(k) * dr, r1 = r0 + dr;
        const double shell = std::numbers::pi * (r1 * r1 - r0 * r0);
        out[k].r = r0 + 0.5 * dr;
        out[k].pairs = count[k];
        out[k].g = refs > 0 ? static_cast<double>(count[k]) / (static_cast<double>(refs) * rho * shell)
                            : std::numeric_limits<double>::quiet_NaN();
    }
    return out;
}

std::vector<Mode> structure_factor(const std::vector<Point>& p, const Box& b, double k_max) {
    if (!(k_max > 0)) throw std::invalid_argument("structure_factor: k_max must be positive");
    const double tau = 2.0 * std::numbers::pi;
    const int mx = static_cast<int>(k_max * b.Lx / tau), my = static_cast<int>(k_max * b.Ly / tau);
    const std::size_t n = p.size();
    // Phase tables, contiguous in the point index: e^{-i 2 pi nx x / Lx} for nx in [0, mx] and
    // e^{-i 2 pi ny y / Ly} for ny in [-my, my].
    const auto row = [n](int r) { return static_cast<std::size_t>(r) * n; };
    std::vector<double> cxr(row(mx + 1)), cxi(row(mx + 1)), cyr(row(2 * my + 1)), cyi(row(2 * my + 1));
    for (std::size_t j = 0; j < n; ++j) {
        for (int i = 0; i <= mx; ++i) {
            const double ph = -tau * i * p[j].x / b.Lx;
            cxr[row(i) + j] = std::cos(ph), cxi[row(i) + j] = std::sin(ph);
        }
        for (int i = -my; i <= my; ++i) {
            const double ph = -tau * i * p[j].y / b.Ly;
            cyr[row(i + my) + j] = std::cos(ph), cyi[row(i + my) + j] = std::sin(ph);
        }
    }
    std::vector<Mode> out;
    for (int ix = 0; ix <= mx; ++ix)
        for (int iy = -my; iy <= my; ++iy) {
            if (!(ix > 0 || iy > 0)) continue;
            const double kx = tau * ix / b.Lx, ky = tau * iy / b.Ly;
            if (kx * kx + ky * ky > k_max * k_max) continue;
            const double *ar = &cxr[row(ix)], *ai = &cxi[row(ix)], *br = &cyr[row(iy + my)], *bi = &cyi[row(iy + my)];
            double re = 0, im = 0;
            for (std::size_t j = 0; j < n; ++j) {
                re += ar[j] * br[j] - ai[j] * bi[j];
                im += ar[j] * bi[j] + ai[j] * br[j];
            }
            out.push_back({kx, ky, (re * re + im * im) / static_cast<double>(n)});
        }
    return out;
}

}  // namespace hg
