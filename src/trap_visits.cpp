#include "trap_visits.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "array_structure.hpp"

namespace hg {

std::vector<TrapSite> trap_sites(const Obstacles& obs, double grain, double y_shift) {
    std::vector<TrapSite> out;
    for (const auto& t : v_traps(obs.points, dynamic_box(obs), obs.R, grain)) out.push_back({t.grain.x, t.grain.y + y_shift});
    return out;
}

TrapVisitRecorder::TrapVisitRecorder(std::vector<TrapSite> sites, double Lx, bool periodic_x, double radius,
                                     double capture_tol)
    : sites_(std::move(sites)), Lx_(Lx), radius_(radius), tol_(capture_tol), periodic_(periodic_x) {
    if (!(radius > 0) || !(Lx > 0)) throw std::invalid_argument("TrapVisitRecorder: radius and Lx must be positive");
    double ymin = 0.0, ymax = 1.0;
    if (!sites_.empty()) {
        ymin = ymax = sites_[0].y;
        for (const auto& s : sites_) ymin = std::min(ymin, s.y), ymax = std::max(ymax, s.y);
    }
    y0_ = ymin - radius_;
    ncx_ = std::max(1, static_cast<int>(Lx_ / radius_));
    ncy_ = std::max(1, static_cast<int>((ymax - ymin + 2 * radius_) / radius_));
    cw_ = Lx_ / ncx_;
    ch_ = (ymax - ymin + 2 * radius_) / ncy_;
    cells_.assign(static_cast<std::size_t>(ncx_) * static_cast<std::size_t>(ncy_), {});
    for (std::size_t i = 0; i < sites_.size(); ++i) {
        const int cx = std::clamp(static_cast<int>(sites_[i].x / cw_), 0, ncx_ - 1);
        const int cy = std::clamp(static_cast<int>((sites_[i].y - y0_) / ch_), 0, ncy_ - 1);
        cells_[static_cast<std::size_t>(cx) + static_cast<std::size_t>(ncx_) * static_cast<std::size_t>(cy)].push_back(static_cast<int>(i));
    }
}

double TrapVisitRecorder::dx_(double a, double b) const {
    double d = a - b;
    if (periodic_) d -= Lx_ * std::round(d / Lx_);
    return d;
}

void TrapVisitRecorder::observe(int grain, double t, double x, double y, double vx, double vy) {
    if (static_cast<std::size_t>(grain) >= open_.size()) open_.resize(static_cast<std::size_t>(grain) + 1);
    auto& open = open_[static_cast<std::size_t>(grain)];
    // Close the visits whose site is now out of range.
    for (std::size_t k = 0; k < open.size();) {
        TrapVisit& v = visits_[static_cast<std::size_t>(open[k])];
        const TrapSite& s = sites_[static_cast<std::size_t>(v.site)];
        const double dx = dx_(x, s.x), dy = y - s.y;
        if (dx * dx + dy * dy > radius_ * radius_) {
            v.t_out = t;
            open[k] = open.back();
            open.pop_back();
        } else {
            ++k;
        }
    }
    // Open the visits of the sites in range that the grain is not already visiting.
    const int cx0 = static_cast<int>(std::floor((periodic_ ? x - Lx_ * std::floor(x / Lx_) : x) / cw_));
    const int cy0 = static_cast<int>(std::floor((y - y0_) / ch_));
    const int rx = static_cast<int>(std::ceil(radius_ / cw_)), ry = static_cast<int>(std::ceil(radius_ / ch_));
    for (int j = cy0 - ry; j <= cy0 + ry; ++j) {
        if (j < 0 || j >= ncy_) continue;
        for (int i = cx0 - rx; i <= cx0 + rx; ++i) {
            int ii = i;
            if (periodic_) ii = ((i % ncx_) + ncx_) % ncx_;
            else if (i < 0 || i >= ncx_) continue;
            for (int s : cells_[static_cast<std::size_t>(ii) + static_cast<std::size_t>(ncx_) * static_cast<std::size_t>(j)]) {
                const TrapSite& site = sites_[static_cast<std::size_t>(s)];
                const double dx = dx_(x, site.x), dy = y - site.y;
                if (dx * dx + dy * dy > radius_ * radius_) continue;
                bool already = false;
                for (int vi : open) already = already || visits_[static_cast<std::size_t>(vi)].site == s;
                if (already) continue;
                TrapVisit v;
                v.grain = grain;
                v.site = s;
                v.t_in = t;
                v.dx = dx;
                v.dy = dy;
                v.vx = vx;
                v.vy = vy;
                open.push_back(static_cast<int>(visits_.size()));
                visits_.push_back(v);
            }
        }
    }
}

void TrapVisitRecorder::finish(int grain, double t, double x, double y, bool trapped) {
    if (static_cast<std::size_t>(grain) >= open_.size()) return;
    auto& open = open_[static_cast<std::size_t>(grain)];
    for (int vi : open) {
        TrapVisit& v = visits_[static_cast<std::size_t>(vi)];
        const TrapSite& s = sites_[static_cast<std::size_t>(v.site)];
        const double dx = dx_(x, s.x), dy = y - s.y;
        if (trapped && dx * dx + dy * dy <= tol_ * tol_) v.captured = true;   // t_out stays NaN
        else v.t_out = t;
    }
    open.clear();
}

}  // namespace hg
