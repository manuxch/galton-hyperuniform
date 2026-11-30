#include "trap_bias.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace hg {

namespace {

double wrap(double v, double L) {
    v -= L * std::floor(v / L);
    return v >= L ? 0.0 : v;
}

double min_image(double d, double L) { return d - L * std::round(d / L); }

}  // namespace

TrapPairBias::TrapPairBias(const std::vector<Point>& p, double Lx, double Ly, double R, double dg,
                           std::vector<PenaltyStep> steps, double reward, double block, double triplet, double narrow)
    : Lx_(Lx), Ly_(Ly), R_(R), dg_(dg), reward_(reward), block_k_(block), tri_k_(triplet), narrow_k_(narrow), steps_(std::move(steps)) {
    if (!(R > 0) || !(dg > 0)) throw std::invalid_argument("TrapPairBias: R and the grain diameter must be positive");
    if (steps_.empty()) throw std::invalid_argument("TrapPairBias: need at least one step");
    for (std::size_t k = 0; k < steps_.size(); ++k)
        if (!(steps_[k].r > 0) || (k > 0 && !(steps_[k].r > steps_[k - 1].r)))
            throw std::invalid_argument("TrapPairBias: the steps must have increasing positive r");
    const double reach = 2 * (2 * R + dg) + steps_.back().r * dg;
    if (!(4 * reach < std::min(Lx, Ly))) throw std::invalid_argument("TrapPairBias: the box is too small for the penalty range");
    const double cell = 2.5 * (2 * R + dg) * (1 + 1e-6) + 1e-6;
    ncx_ = std::max(1, static_cast<int>(Lx / cell));
    ncy_ = std::max(1, static_cast<int>(Ly / cell));
    if (ncx_ < 3 || ncy_ < 3) throw std::invalid_argument("TrapPairBias: the box must hold three cells per side");
    cells_.assign(static_cast<std::size_t>(ncx_ * ncy_), {});
    cell_.resize(p.size());
    for (std::size_t k = 0; k < p.size(); ++k) {
        cell_[k] = cell_of(p[k].x, p[k].y);
        cells_[static_cast<std::size_t>(cell_[k])].push_back(k);
    }
    traps_ = traps_from_scratch(p);
    block_.clear();
    tri_.clear();
    for (const auto& t : traps_) {
        block_.push_back(block_count(t, p));
        tri_.push_back(triplet_count(t, p));
    }
    narrow_ = narrow_count(p);
    energy_ = energy_of_traps();
}

int TrapPairBias::narrow_of(std::size_t i, double x, double y, const std::vector<Point>& p) const {
    const double lo = 2 * R_ + dg_, hi = 2 * R_ + 1.5 * dg_;  // centre distances of a free gap in [dg, 1.5 dg)
    std::vector<std::size_t> cand;
    near(x, y, hi, i, x, y, p, cand);
    int n = 0;
    for (const std::size_t k : cand) {
        if (k == i) continue;
        const double d = std::hypot(min_image(p[k].x - x, Lx_), min_image(p[k].y - y, Ly_));
        if (d >= lo && d < hi) ++n;
    }
    return n;
}

long TrapPairBias::narrow_count(const std::vector<Point>& p) const {
    long n = 0;
    for (std::size_t i = 0; i < p.size(); ++i) n += narrow_of(i, p[i].x, p[i].y, p);
    return n / 2;
}

long TrapPairBias::total_block() const {
    long s = 0;
    for (const int b : block_) s += b;
    return s;
}

long TrapPairBias::total_triplet() const {
    long s = 0;
    for (const int b : tri_) s += b;
    return s;
}

// Obstacles other than the holders within 2R + dg of either holder (each counted once), point i taken at (x, y). The holders
// are within R + dg/2 of the site, so every such obstacle lies within 3R + 1.5 dg of it: one near() call around the site.
int TrapPairBias::triplet_count_moved(const VTrap& t, std::size_t i, double x, double y, const std::vector<Point>& p) const {
    const double lmax = 2 * R_ + dg_;
    const auto pos = [&](std::size_t k) { return k == i ? Point{x, y} : p[k]; };
    const Point a = pos(t.i), b = pos(t.j);
    std::vector<std::size_t> cand;
    near(t.grain.x, t.grain.y, 3 * R_ + 1.5 * dg_ + 1e-9, i, x, y, p, cand);
    int n = 0;
    for (const std::size_t k : cand) {
        if (k == t.i || k == t.j) continue;
        const Point q = pos(k);
        if (std::hypot(min_image(q.x - a.x, Lx_), min_image(q.y - a.y, Ly_)) < lmax ||
            std::hypot(min_image(q.x - b.x, Lx_), min_image(q.y - b.y, Ly_)) < lmax)
            ++n;
    }
    return n;
}

int TrapPairBias::triplet_count(const VTrap& t, const std::vector<Point>& p) const {
    return triplet_count_moved(t, p.size(), 0.0, 0.0, p);
}

int TrapPairBias::block_count_moved(const VTrap& t, std::size_t i, double x, double y, const std::vector<Point>& p) const {
    const double lo = R_ + 0.5 * dg_, hi = R_ + 1.5 * dg_;  // contact with the resting grain; free gap below dg
    std::vector<std::size_t> cand;
    near(t.grain.x, t.grain.y, hi, i, x, y, p, cand);
    int n = 0;
    for (const std::size_t k : cand) {
        if (k == t.i || k == t.j) continue;
        const double px = k == i ? x : p[k].x, py = k == i ? y : p[k].y;
        const double d = std::hypot(min_image(px - t.grain.x, Lx_), min_image(py - t.grain.y, Ly_));
        if (d >= lo * (1 - 1e-9) && d < hi) ++n;
    }
    return n;
}

int TrapPairBias::block_count(const VTrap& t, const std::vector<Point>& p) const {
    return block_count_moved(t, p.size(), 0.0, 0.0, p);
}

int TrapPairBias::cell_of(double x, double y) const {
    const int i = std::clamp(static_cast<int>(x / Lx_ * ncx_), 0, ncx_ - 1);
    const int j = std::clamp(static_cast<int>(y / Ly_ * ncy_), 0, ncy_ - 1);
    return j * ncx_ + i;
}

void TrapPairBias::near(double cx, double cy, double hw, std::size_t i, double x, double y, const std::vector<Point>& p,
                        std::vector<std::size_t>& out) const {
    out.clear();
    const auto take = [&](std::size_t k) {
        const double px = k == i ? x : p[k].x, py = k == i ? y : p[k].y;
        if (std::abs(min_image(px - cx, Lx_)) < hw && std::abs(min_image(py - cy, Ly_)) < hw) out.push_back(k);
    };
    const int c = cell_of(cx, cy), ci = c % ncx_, cj = c / ncx_;
    // hw is at most one cell: the 3 x 3 block around (cx, cy) holds every point within it.
    for (int dj = -1; dj <= 1; ++dj)
        for (int di = -1; di <= 1; ++di) {
            const int ii = (ci + di + ncx_) % ncx_, jj = (cj + dj + ncy_) % ncy_;
            for (const std::size_t k : cells_[static_cast<std::size_t>(jj * ncx_ + ii)])
                if (k != i) take(k);
        }
    // i == p.size() means "no point moved" (the recounts): there is no such point to add, and taking it would add a
    // phantom obstacle at (x, y) = (0, 0) to every trap near the origin.
    if (i < p.size()) take(i);
}

double TrapPairBias::w(double r) const {
    const double s = r / dg_;
    for (const auto& st : steps_)
        if (s < st.r) return st.k;
    return 0.0;
}

double TrapPairBias::site_distance(const Point& a, const Point& b) const {
    return std::hypot(min_image(a.x - b.x, Lx_), min_image(a.y - b.y, Ly_));
}

std::vector<VTrap> TrapPairBias::traps_from_scratch(const std::vector<Point>& p) const {
    auto t = v_traps(p, Box{Lx_, Ly_, true, true}, R_, dg_);
    for (auto& v : t) v.grain = {wrap(v.grain.x, Lx_), wrap(v.grain.y, Ly_)};
    return t;
}

double TrapPairBias::energy_of_traps() const {
    double e = 0.0;
    for (std::size_t a = 0; a < traps_.size(); ++a)
        for (std::size_t b = a + 1; b < traps_.size(); ++b) e += w(site_distance(traps_[a].grain, traps_[b].grain));
    return e - reward_ * static_cast<double>(traps_.size()) + block_k_ * static_cast<double>(total_block()) +
           tri_k_ * static_cast<double>(total_triplet()) + narrow_k_ * static_cast<double>(narrow_);
}

// Traps whose two obstacles are both flagged in in_l (within 2R + dg of the old or the new position of
// point i), with point i at (x, y), among those whose pair midpoint is nearer the centre (cx, cy) than
// the other centre (ox, oy); ties go to the centre with prefer set. Such a midpoint lies within
// 1.5 (2R + dg) of the centre, the site within R + dg/2 of the midpoint and any blocking obstacle within
// R + dg/2 of the site: a local pattern of half-width 2.5 (2R + dg) around the centre holds them all.
std::vector<VTrap> TrapPairBias::local_traps(std::size_t i, double x, double y, const std::vector<Point>& p,
                                             const std::vector<char>& in_l, double cx, double cy, double ox, double oy,
                                             bool prefer) const {
    const double hw = 2.5 * (2 * R_ + dg_) * (1 + 1e-9) + 1e-9, side = 2 * hw;
    const double odx = min_image(ox - cx, Lx_), ody = min_image(oy - cy, Ly_);
    std::vector<Point> loc;
    std::vector<std::size_t> idx;
    std::vector<std::size_t> cand;
    near(cx, cy, hw, i, x, y, p, cand);
    for (const std::size_t k : cand) {
        const double px = k == i ? x : p[k].x, py = k == i ? y : p[k].y;
        loc.push_back({min_image(px - cx, Lx_) + hw, min_image(py - cy, Ly_) + hw});
        idx.push_back(k);
    }
    std::vector<VTrap> out;
    for (const auto& t : v_traps(loc, Box{side, side, false, false}, R_, dg_)) {
        const std::size_t a = idx[t.i], b = idx[t.j];
        if (!in_l[a] || !in_l[b]) continue;
        const double mx = 0.5 * (loc[t.i].x + loc[t.j].x) - hw, my = 0.5 * (loc[t.i].y + loc[t.j].y) - hw;
        const double d_here = std::hypot(mx, my), d_other = std::hypot(mx - odx, my - ody);
        if (prefer ? d_here > d_other : d_here >= d_other) continue;
        out.push_back({std::min(a, b), std::max(a, b), Point{wrap(t.grain.x - hw + cx, Lx_), wrap(t.grain.y - hw + cy, Ly_)}});
    }
    return out;
}

double TrapPairBias::delta(std::size_t i, double x, double y, const std::vector<Point>& p) {
    const double lmax = 2 * R_ + dg_;
    if (in_l_.size() != p.size()) in_l_.assign(p.size(), 0);
    std::vector<char>& in_l = in_l_;
    std::vector<std::size_t> flagged{i};
    in_l[i] = 1;
    std::vector<std::size_t> cand;
    for (const auto& [cx, cy] : {std::pair{p[i].x, p[i].y}, std::pair{x, y}}) {
        near(cx, cy, lmax, i, p[i].x, p[i].y, p, cand);
        for (const std::size_t k : cand)
            if (k != i && !in_l[k] && std::hypot(min_image(p[k].x - cx, Lx_), min_image(p[k].y - cy, Ly_)) < lmax) {
                in_l[k] = 1;
                flagged.push_back(k);
            }
    }
    pend_remove_.clear();
    for (std::size_t t = 0; t < traps_.size(); ++t)
        if (in_l[traps_[t].i] && in_l[traps_[t].j]) pend_remove_.push_back(t);
    // Recomputed in two local patterns, around the new and the old position, each pair in the one whose
    // centre is nearer its midpoint.
    auto add = local_traps(i, x, y, p, in_l, x, y, p[i].x, p[i].y, true);
    for (const auto& t : local_traps(i, x, y, p, in_l, p[i].x, p[i].y, x, y, false)) add.push_back(t);
    pend_add_ = std::move(add);
    if (removed_.size() < traps_.size()) removed_.resize(traps_.size() + 64, 0);
    std::vector<char>& removed = removed_;
    for (const auto t : pend_remove_) removed[t] = 1;
    double de = 0.0;
    for (std::size_t t : pend_remove_) {
        for (std::size_t u = 0; u < traps_.size(); ++u)
            if (!removed[u]) de -= w(site_distance(traps_[t].grain, traps_[u].grain));
    }
    for (std::size_t a = 0; a < pend_remove_.size(); ++a)
        for (std::size_t b = a + 1; b < pend_remove_.size(); ++b)
            de -= w(site_distance(traps_[pend_remove_[a]].grain, traps_[pend_remove_[b]].grain));
    for (const auto& t : pend_add_) {
        for (std::size_t u = 0; u < traps_.size(); ++u)
            if (!removed[u]) de += w(site_distance(t.grain, traps_[u].grain));
    }
    for (std::size_t a = 0; a < pend_add_.size(); ++a)
        for (std::size_t b = a + 1; b < pend_add_.size(); ++b) de += w(site_distance(pend_add_[a].grain, pend_add_[b].grain));
    de -= reward_ * (static_cast<double>(pend_add_.size()) - static_cast<double>(pend_remove_.size()));
    // Passages closed: the recomputed traps with their counts, and the kept traps whose site is near enough
    // to the old or the new position of point i for it to enter or leave their count.
    pend_add_block_.clear();
    pend_near_.clear();
    {
        const double reach = R_ + 1.5 * dg_;
        long db = 0;
        for (const auto t : pend_remove_) db -= block_[t];
        for (const auto& t : pend_add_) {
            pend_add_block_.push_back(block_count_moved(t, i, x, y, p));
            db += pend_add_block_.back();
        }
        for (std::size_t u = 0; u < traps_.size(); ++u) {
            if (removed[u]) continue;
            const Point& g = traps_[u].grain;
            if (std::hypot(min_image(g.x - p[i].x, Lx_), min_image(g.y - p[i].y, Ly_)) >= reach &&
                std::hypot(min_image(g.x - x, Lx_), min_image(g.y - y, Ly_)) >= reach)
                continue;
            const int nb = block_count_moved(traps_[u], i, x, y, p);
            if (nb != block_[u]) {
                pend_near_.push_back({u, nb});
                db += nb - block_[u];
            }
        }
        if (block_k_ != 0.0) de += block_k_ * static_cast<double>(db);
    }
    // Triplets: the recomputed traps, and the kept traps with a holder within 2R + dg of the old or the new position of
    // point i (their holders never move: a trap held by point i is always recomputed).
    pend_add_tri_.clear();
    pend_near_tri_.clear();
    {
        const auto close = [&](const Point& h) {
            return std::hypot(min_image(h.x - p[i].x, Lx_), min_image(h.y - p[i].y, Ly_)) < lmax * (1 + 1e-9) ||
                   std::hypot(min_image(h.x - x, Lx_), min_image(h.y - y, Ly_)) < lmax * (1 + 1e-9);
        };
        long dt = 0;
        for (const auto t : pend_remove_) dt -= tri_[t];
        for (const auto& t : pend_add_) {
            pend_add_tri_.push_back(triplet_count_moved(t, i, x, y, p));
            dt += pend_add_tri_.back();
        }
        for (std::size_t u = 0; u < traps_.size(); ++u) {
            if (removed[u]) continue;
            if (!close(p[traps_[u].i]) && !close(p[traps_[u].j])) continue;
            const int nt = triplet_count_moved(traps_[u], i, x, y, p);
            if (nt != tri_[u]) {
                pend_near_tri_.push_back({u, nt});
                dt += nt - tri_[u];
            }
        }
        if (tri_k_ != 0.0) de += tri_k_ * static_cast<double>(dt);
    }
    // Narrow pairs: only the pairs of point i change (counted always, so that total_narrow() stays exact).
    pend_dn_ = narrow_of(i, x, y, p) - narrow_of(i, p[i].x, p[i].y, p);
    if (narrow_k_ != 0.0) de += narrow_k_ * static_cast<double>(pend_dn_);
    for (const auto t : pend_remove_) removed[t] = 0;
    std::sort(pend_remove_.rbegin(), pend_remove_.rend());
    for (const std::size_t k : flagged) in_l[k] = 0;
    pend_i_ = i, pend_x_ = x, pend_y_ = y;
    pend_de_ = de;
    return de;
}

void TrapPairBias::accept() {
    for (const auto& [u, nb] : pend_near_) block_[u] = nb;  // indices before the removals
    for (const auto& [u, nt] : pend_near_tri_) tri_[u] = nt;
    for (const auto t : pend_remove_) {  // descending, so the swaps never touch a pending index
        traps_[t] = traps_.back();
        traps_.pop_back();
        block_[t] = block_.back();
        block_.pop_back();
        tri_[t] = tri_.back();
        tri_.pop_back();
    }
    traps_.insert(traps_.end(), pend_add_.begin(), pend_add_.end());
    block_.insert(block_.end(), pend_add_block_.begin(), pend_add_block_.end());
    tri_.insert(tri_.end(), pend_add_tri_.begin(), pend_add_tri_.end());
    energy_ += pend_de_;
    narrow_ += pend_dn_;
    auto& old = cells_[static_cast<std::size_t>(cell_[pend_i_])];
    *std::find(old.begin(), old.end(), pend_i_) = old.back();
    old.pop_back();
    cell_[pend_i_] = cell_of(pend_x_, pend_y_);
    cells_[static_cast<std::size_t>(cell_[pend_i_])].push_back(pend_i_);
    pend_remove_.clear();
    pend_add_.clear();
    pend_add_block_.clear();
    pend_add_tri_.clear();
    pend_near_.clear();
    pend_near_tri_.clear();
}

}  // namespace hg
