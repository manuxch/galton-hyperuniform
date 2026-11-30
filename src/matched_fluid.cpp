#include "matched_fluid.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "text.hpp"

namespace hg {

double PairPotential::at(double r) const {
    // Linear between bin centres, so that u is continuous: a step at every bin edge shapes g inside
    // the bins, and a count up to a threshold that falls inside a bin (a passage, r < 2R + d) then
    // misses the reference even when the counts per bin agree. Bins wholly inside the core take
    // the value of the first bin above it; beyond the last centre u goes linearly to 0 at r_cut.
    const double rc = r_cut();
    if (!(r < rc) || u.empty()) return 0.0;
    const auto first = static_cast<std::size_t>(std::floor(r_core / dr));  // first bin above the core
    const auto value = [&](std::size_t k) { return u[std::max(k, std::min(first, u.size() - 1))]; };
    const double x = r / dr - 0.5;  // in units of bins, 0 at the first centre
    if (x <= 0) return value(0);
    const auto k = static_cast<std::size_t>(x);
    const double f = x - static_cast<double>(k);
    if (k + 1 >= u.size()) return value(u.size() - 1) * (rc - r) / (0.5 * dr);
    return (1 - f) * value(k) + f * value(k + 1);
}

FluidMC::FluidMC(double Lx, double Ly, int n, PairPotential pot, std::uint64_t seed)
    : Lx_(Lx), Ly_(Ly), pot_(std::move(pot)), rng_(seed) {
    if (n < 2) throw std::invalid_argument("FluidMC: need at least two points");
    init_cells();
    step_ = 0.2 * std::sqrt(Lx * Ly / n);
    // Random sequential adsorption at the hard core.
    const long max_tries = 1000L * n;
    long tries = 0;
    while (static_cast<int>(p_.size()) < n) {
        if (++tries > max_tries)
            throw std::runtime_error(std::format("FluidMC: could not place {} points with core {}", n, pot_.r_core));
        const double x = rng_.uniform(0.0, Lx), y = rng_.uniform(0.0, Ly);
        bool overlap = false;
        (void)energy_of(p_.size(), x, y, overlap);
        if (overlap) continue;
        p_.push_back({x, y});
        cell_.push_back(0);
        cell_insert(p_.size() - 1);
    }
}

FluidMC::FluidMC(double Lx, double Ly, std::vector<Point> start, PairPotential pot, std::uint64_t seed)
    : Lx_(Lx), Ly_(Ly), pot_(std::move(pot)), rng_(seed) {
    if (start.size() < 2) throw std::invalid_argument("FluidMC: need at least two points");
    init_cells();
    step_ = 0.2 * std::sqrt(Lx * Ly / static_cast<double>(start.size()));
    for (const auto& q : start) {
        if (!(q.x >= 0 && q.x < Lx && q.y >= 0 && q.y < Ly)) throw std::invalid_argument("FluidMC: a start point is outside the box");
        bool overlap = false;
        (void)energy_of(p_.size(), q.x, q.y, overlap);
        if (overlap) throw std::invalid_argument("FluidMC: two start points are closer than the core");
        p_.push_back(q);
        cell_.push_back(0);
        cell_insert(p_.size() - 1);
    }
}

void FluidMC::init_cells() {
    if (!(pot_.dr > 0) || pot_.u.empty() || !(pot_.r_core > 0) || !(pot_.r_core < pot_.r_cut()))
        throw std::invalid_argument("FluidMC: need dr > 0, a table, and 0 < r_core < r_cut");
    const double cell = pot_.r_cut();
    if (!(2 * cell < Lx_) || !(2 * cell < Ly_)) throw std::invalid_argument("FluidMC: r_cut must be below half of each side");
    ncx_ = static_cast<int>(Lx_ / cell);
    ncy_ = static_cast<int>(Ly_ / cell);
    if (ncx_ < 3 || ncy_ < 3) throw std::invalid_argument("FluidMC: the box must hold three cut-off lengths per side");
    cells_.assign(static_cast<std::size_t>(ncx_ * ncy_), {});
}

void FluidMC::set_potential(const PairPotential& pot) {
    if (pot.r_core != pot_.r_core || pot.dr != pot_.dr || pot.u.size() != pot_.u.size())
        throw std::invalid_argument("FluidMC::set_potential: core, bins and cut-off must not change");
    pot_ = pot;
}

int FluidMC::cell_of(double x, double y) const {
    const int i = std::clamp(static_cast<int>(x / Lx_ * ncx_), 0, ncx_ - 1);
    const int j = std::clamp(static_cast<int>(y / Ly_ * ncy_), 0, ncy_ - 1);
    return j * ncx_ + i;
}

void FluidMC::cell_insert(std::size_t i) {
    cell_[i] = cell_of(p_[i].x, p_[i].y);
    cells_[static_cast<std::size_t>(cell_[i])].push_back(i);
}

void FluidMC::cell_remove(std::size_t i) {
    auto& c = cells_[static_cast<std::size_t>(cell_[i])];
    const auto it = std::find(c.begin(), c.end(), i);
    *it = c.back();
    c.pop_back();
}

double FluidMC::energy_of(std::size_t i, double x, double y, bool& overlap) const {
    const int c = cell_of(x, y), ci = c % ncx_, cj = c / ncx_;
    const double core2 = pot_.r_core * pot_.r_core, cut2 = pot_.r_cut() * pot_.r_cut();
    double e = 0.0;
    overlap = false;
    for (int dj = -1; dj <= 1; ++dj)
        for (int di = -1; di <= 1; ++di) {
            const int ii = (ci + di + ncx_) % ncx_, jj = (cj + dj + ncy_) % ncy_;
            for (const std::size_t k : cells_[static_cast<std::size_t>(jj * ncx_ + ii)]) {
                if (k == i) continue;
                double dx = p_[k].x - x, dy = p_[k].y - y;
                dx -= Lx_ * std::round(dx / Lx_);
                dy -= Ly_ * std::round(dy / Ly_);
                const double r2 = dx * dx + dy * dy;
                if (r2 < core2) {
                    overlap = true;
                    return 0.0;
                }
                if (r2 < cut2) e += pot_.at(std::sqrt(r2));
            }
        }
    return e;
}

void FluidMC::sweep(int n, MoveBias* bias) {
    const std::size_t np = p_.size();
    for (int s = 0; s < n; ++s) {
        long acc = 0;
        for (std::size_t t = 0; t < np; ++t) {
            const auto i = static_cast<std::size_t>(rng_.below(np));
            double x = p_[i].x + rng_.uniform(-step_, step_), y = p_[i].y + rng_.uniform(-step_, step_);
            x -= Lx_ * std::floor(x / Lx_);
            y -= Ly_ * std::floor(y / Ly_);
            if (x >= Lx_) x = 0.0;
            if (y >= Ly_) y = 0.0;
            bool overlap = false;
            const double e_new = energy_of(i, x, y, overlap);
            if (overlap) continue;
            bool dummy = false;
            double de = e_new - energy_of(i, p_[i].x, p_[i].y, dummy);
            if (bias) de += bias->delta(i, x, y, p_);
            if (de <= 0 || rng_.uniform() < std::exp(-de)) {
                if (bias) bias->accept();
                cell_remove(i);
                p_[i] = {x, y};
                cell_insert(i);
                ++acc;
            }
        }
        tried_ += static_cast<long>(np);
        accepted_ += acc;
        // Adapt the step between sweeps towards 40 % acceptance.
        step_ *= static_cast<double>(acc) > 0.4 * static_cast<double>(np) ? 1.05 : 1 / 1.05;
        step_ = std::clamp(step_, 1e-4, 0.25 * std::min(Lx_, Ly_));
    }
}

double FluidMC::acceptance() const {
    return tried_ > 0 ? static_cast<double>(accepted_) / static_cast<double>(tried_) : 0.0;
}

std::vector<double> reference_g(const std::vector<Obstacles>& refs, double dr, double r_cut) {
    if (refs.empty()) throw std::invalid_argument("reference_g: no reference pattern");
    std::vector<double> g;
    for (const auto& o : refs) {
        const auto gr = pair_correlation(o.points, Box{o.Lx, o.Ly, true, true}, r_cut, dr);
        if (g.empty()) g.assign(gr.size(), 0.0);
        for (std::size_t k = 0; k < gr.size(); ++k) g[k] += gr[k].g / static_cast<double>(refs.size());
    }
    return g;
}

IbiResult fit_potential(double Lx, double Ly, int n, double r_core, double dr, const std::vector<double>& g_ref,
                        const IbiOptions& opt, std::uint64_t seed, void (*log)(const IbiStep&)) {
    if (g_ref.empty() || opt.iterations < 1 || opt.samples < 1) throw std::invalid_argument("fit_potential: bad options");
    if (!opt.u_start.empty() && opt.u_start.size() != g_ref.size())
        throw std::invalid_argument("fit_potential: the starting potential has other bins");
    IbiResult res;
    res.g_ref = g_ref;
    res.pot.r_core = r_core;
    res.pot.dr = dr;
    res.pot.u.resize(g_ref.size());
    const auto active = [&](std::size_t k) { return static_cast<double>(k + 1) * dr > r_core; };
    for (std::size_t k = 0; k < g_ref.size(); ++k)
        res.pot.u[k] = !opt.u_start.empty() ? opt.u_start[k]
                       : g_ref[k] > 0 ? std::clamp(-std::log(g_ref[k]), -opt.u_max, opt.u_max)
                                      : opt.u_max;
    // Independent chains, one per thread: the short-range pair counts relax over thousands of
    // sweeps, so one chain gives a noisy g per iteration and the fit chases that noise.
    const int nchains = std::max(1, opt.chains);
    std::vector<FluidMC> chains;
    for (int c = 0; c < nchains; ++c) chains.emplace_back(Lx, Ly, n, res.pot, seed + 7919 * static_cast<std::uint64_t>(c));
    const double r_cut = res.pot.r_cut();
    const std::size_t nb = g_ref.size();
    const double weight = 1.0 / (static_cast<double>(opt.samples) * nchains);
    for (int it = 1; it <= opt.iterations; ++it) {
        std::vector<std::vector<double>> gc(static_cast<std::size_t>(nchains)), sc(gc.size()), cc(gc.size());
        std::vector<std::thread> threads;
        for (int c = 0; c < nchains; ++c)
            threads.emplace_back([&, c] {
                const auto ci = static_cast<std::size_t>(c);
                FluidMC& mc = chains[ci];
                auto& g = gc[ci];
                auto& ms = sc[ci];
                auto& cv = cc[ci];
                g.assign(nb, 0.0), ms.assign(nb, 0.0), cv.assign(opt.inverse_mc ? nb * nb : 0, 0.0);
                mc.set_potential(res.pot);
                mc.sweep(opt.equilibration_sweeps * (it == 1 ? 10 : 1));
                for (int s = 0; s < opt.samples; ++s) {
                    mc.sweep(opt.sweeps_between);
                    const auto gr = pair_correlation(mc.points(), mc.box(), r_cut, dr);
                    for (std::size_t k = 0; k < nb; ++k) g[k] += gr[k].g * weight;
                    if (opt.inverse_mc)  // unordered pair counts per bin, and their second moments
                        for (std::size_t j = 0; j < nb; ++j) {
                            const double sj = 0.5 * static_cast<double>(gr[j].pairs);
                            ms[j] += sj * weight;
                            for (std::size_t k = 0; k < nb; ++k) cv[j * nb + k] += sj * 0.5 * static_cast<double>(gr[k].pairs) * weight;
                        }
                }
            });
        for (auto& t : threads) t.join();
        std::vector<double> g(nb, 0.0), mean_s(nb, 0.0), cov(opt.inverse_mc ? nb * nb : 0, 0.0);
        for (std::size_t c = 0; c < gc.size(); ++c) {
            for (std::size_t k = 0; k < nb; ++k) g[k] += gc[c][k], mean_s[k] += sc[c][k];
            for (std::size_t k = 0; k < cov.size(); ++k) cov[k] += cc[c][k];
        }
        FluidMC& mc = chains.front();
        IbiStep st;
        st.iteration = it;
        st.acceptance = mc.acceptance();
        double sum2 = 0;
        int m = 0;
        for (std::size_t k = 0; k < g.size(); ++k)
            if (active(k)) {
                const double d = g[k] - g_ref[k];
                sum2 += d * d, ++m;
                st.max_abs = std::max(st.max_abs, std::abs(d));
            }
        st.rms = m > 0 ? std::sqrt(sum2 / m) : 0.0;
        res.history.push_back(st);
        res.g = g;
        if (log) log(st);
        if (it == opt.iterations) break;  // keep the potential that produced the last g
        if (opt.inverse_mc) {
            // Expected unordered pairs per bin of the reference, on the torus.
            const double rho = n / (Lx * Ly);
            std::vector<std::size_t> idx;  // bins that are fitted
            for (std::size_t k = 0; k < nb; ++k)
                if (active(k) && g_ref[k] > 0) idx.push_back(k);
            const std::size_t m2 = idx.size();
            std::vector<double> A(m2 * m2), b(m2);
            for (std::size_t a2 = 0; a2 < m2; ++a2) {
                const std::size_t j = idx[a2];
                const double r0 = dr * static_cast<double>(j), r1 = r0 + dr;
                const double s_ref = g_ref[j] * 0.5 * n * rho * std::numbers::pi * (r1 * r1 - r0 * r0);
                b[a2] = mean_s[j] - s_ref;
                for (std::size_t c = 0; c < m2; ++c)
                    A[a2 * m2 + c] = cov[j * nb + idx[c]] - mean_s[j] * mean_s[idx[c]];
            }
            // Ridge relative to each bin's own variance: the short-range bins, with few pairs and a
            // small variance, would be frozen by a ridge scaled with the mean diagonal.
            for (std::size_t a2 = 0; a2 < m2; ++a2) A[a2 * m2 + a2] *= 1 + opt.ridge;
            // Gaussian elimination with partial pivoting.
            for (std::size_t c = 0; c < m2; ++c) {
                std::size_t piv = c;
                for (std::size_t r = c + 1; r < m2; ++r)
                    if (std::abs(A[r * m2 + c]) > std::abs(A[piv * m2 + c])) piv = r;
                if (piv != c) {
                    for (std::size_t q = 0; q < m2; ++q) std::swap(A[c * m2 + q], A[piv * m2 + q]);
                    std::swap(b[c], b[piv]);
                }
                for (std::size_t r = c + 1; r < m2; ++r) {
                    const double f = A[r * m2 + c] / A[c * m2 + c];
                    for (std::size_t q = c; q < m2; ++q) A[r * m2 + q] -= f * A[c * m2 + q];
                    b[r] -= f * b[c];
                }
            }
            for (std::size_t c = m2; c-- > 0;) {
                for (std::size_t q = c + 1; q < m2; ++q) b[c] -= A[c * m2 + q] * b[q];
                b[c] /= A[c * m2 + c];
            }
            for (std::size_t a2 = 0; a2 < m2; ++a2) {
                double& u = res.pot.u[idx[a2]];
                u = std::clamp(u + opt.alpha * b[a2], -opt.u_max, opt.u_max);
            }
            for (std::size_t k = 0; k < nb; ++k)
                if (active(k) && !(g_ref[k] > 0)) res.pot.u[k] = opt.u_max;
            continue;
        }
        for (std::size_t k = 0; k < g.size(); ++k) {
            if (!active(k)) continue;
            double& u = res.pot.u[k];
            if (!(g_ref[k] > 0)) u = opt.u_max;
            else if (g[k] > 0) u += opt.alpha * std::log(g[k] / g_ref[k]);
            else u -= 2 * opt.alpha;
            u = std::clamp(u, -opt.u_max, opt.u_max);
        }
    }
    return res;
}

std::string potential_to_text(const PairPotential& pot, const std::string& header, const std::vector<double>& g_ref,
                              const std::vector<double>& g) {
    const bool with_g = g_ref.size() == pot.u.size() && g.size() == pot.u.size();
    std::string s = header;
    s += std::format("# r_core: {:.17g}\n# dr: {:.17g}\n# bins: {}\n# columns: r_lo u{}\n", pot.r_core, pot.dr, pot.u.size(),
                     with_g ? " g_ref g_fit" : "");
    for (std::size_t k = 0; k < pot.u.size(); ++k) {
        s += std::format("{:.17g} {:.17g}", pot.dr * static_cast<double>(k), pot.u[k]);
        s += with_g ? std::format(" {:.9g} {:.9g}\n", g_ref[k], g[k]) : std::string("\n");
    }
    return s;
}

PairPotential potential_from_text(const std::string& text, const std::string& source) {
    std::map<std::string, std::string> kv;
    PairPotential pot;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            const auto c = line.find(':');
            if (c != std::string::npos) kv[std::string(trim(line.substr(1, c - 1)))] = std::string(trim(line.substr(c + 1)));
            continue;
        }
        std::istringstream row(line);
        double r = 0, u = 0;
        if (!(row >> r >> u)) throw std::runtime_error(source + ": bad row '" + line + "'");
        pot.u.push_back(u);
    }
    const auto num = [&](const char* k) {
        const auto it = kv.find(k);
        const auto v = it == kv.end() ? std::nullopt : parse_double(it->second);
        if (!v) throw std::runtime_error(std::format("{}: missing or bad '{}'", source, k));
        return *v;
    };
    pot.r_core = num("r_core");
    pot.dr = num("dr");
    if (static_cast<double>(pot.u.size()) != num("bins"))
        throw std::runtime_error(std::format("{}: {} rows, header declares {}", source, pot.u.size(), kv["bins"]));
    return pot;
}

}  // namespace hg
