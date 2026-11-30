#include "dispersion.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

#include "random.hpp"
#include "text.hpp"

namespace hg {

namespace {

constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();

/// Sums of powers of the finite values of one column.
struct Sums {
    double n = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    void add(double x) {
        const double x2 = x * x;
        n += 1;
        s1 += x;
        s2 += x2;
        s3 += x2 * x;
        s4 += x2 * x2;
    }
};

/// Pooled raw moments: every arrangement with at least one value has the same weight.
struct Pooled {
    double w = 0, r1 = 0, r2 = 0, r3 = 0, r4 = 0;
    void add(const Sums& s) {
        if (s.n == 0) return;
        w += 1;
        r1 += s.s1 / s.n;
        r2 += s.s2 / s.n;
        r3 += s.s3 / s.n;
        r4 += s.s4 / s.n;
    }
    [[nodiscard]] double mean() const { return w > 0 ? r1 / w : k_nan; }
    [[nodiscard]] double var() const {
        if (w == 0) return k_nan;
        const double m = r1 / w;
        return r2 / w - m * m;
    }
    [[nodiscard]] double alpha2() const {
        if (w == 0) return k_nan;
        const double m = r1 / w, a2 = r2 / w, a3 = r3 / w, a4 = r4 / w;
        const double v = a2 - m * m;
        const double c4 = a4 - 4 * m * a3 + 6 * m * m * a2 - 3 * m * m * m * m;
        return v > 0 ? c4 / (3 * v * v) - 1 : k_nan;
    }
};

double finite_mean(const std::vector<double>& v) {
    double s = 0;
    int n = 0;
    for (const double x : v)
        if (std::isfinite(x)) s += x, ++n;
    return n > 0 ? s / n : k_nan;
}

/// Sample variance (n - 1) of the finite values.
double finite_var(const std::vector<double>& v) {
    const double m = finite_mean(v);
    double s = 0;
    int n = 0;
    for (const double x : v)
        if (std::isfinite(x)) s += (x - m) * (x - m), ++n;
    return n > 1 ? s / (n - 1) : k_nan;
}

/// Linear-interpolated quantile of sorted finite values.
double quantile(const std::vector<double>& sorted, double q) {
    if (sorted.empty()) return k_nan;
    const double h = q * static_cast<double>(sorted.size() - 1);
    const auto i = static_cast<std::size_t>(std::floor(h));
    if (i + 1 >= sorted.size()) return sorted.back();
    return sorted[i] + (h - static_cast<double>(i)) * (sorted[i + 1] - sorted[i]);
}

std::vector<std::uint32_t> all_indices(std::size_t n) {
    std::vector<std::uint32_t> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<std::uint32_t>(i);
    return v;
}

std::vector<std::uint32_t> draw_indices(Rng& rng, std::size_t n) {
    std::vector<std::uint32_t> v(n);
    for (auto& i : v) i = static_cast<std::uint32_t>(rng.below(n));
    return v;
}

}  // namespace

std::vector<Arrangement> group_arrangements(const std::vector<TrajectoryFile>& files) {
    if (files.empty()) throw std::runtime_error("no trajectory files");
    const std::vector<double>& depths = files.front().depths;
    const bool has_times = files.front().has_times;
    std::map<std::string, Arrangement> by_sha;
    std::set<std::pair<std::string, std::string>> seen;
    for (const auto& f : files) {
        if (f.depths != depths)
            throw std::runtime_error(std::format("{}: sample depths differ from those of {}", f.path, files.front().path));
        if (f.has_times != has_times)
            throw std::runtime_error(std::format("{}: mixes files with and without t_at_ columns ({})", f.path,
                                                 files.front().path));
        const std::string& sha = f.get("obstacle_sha256_body");
        const std::string& seed = f.get("seed");
        if (!seen.emplace(sha, seed).second)
            throw std::runtime_error(std::format("{}: arrangement {} with seed {} appears twice", f.path, sha, seed));
        Arrangement& a = by_sha[sha];
        if (a.files.empty()) {
            a.sha256_body = sha;
            a.depths = depths;
            a.has_times = has_times;
            a.values.resize(2 * depths.size() + 2);
        }
        a.files.push_back(f.path);
        for (const auto& r : f.rows) {
            for (std::size_t d = 0; d < depths.size(); ++d) a.values[d].push_back(r.dx_depth[d]);
            a.values[depths.size()].push_back(r.trapped ? k_nan : r.dx);
            a.values[depths.size() + 1].push_back(r.trapped ? k_nan : r.t_exit);
            for (std::size_t d = 0; d < depths.size(); ++d)
                a.values[depths.size() + 2 + d].push_back(has_times ? r.t_depth[d] : k_nan);
            a.trapped.push_back(r.trapped ? 1 : 0);
        }
    }
    std::vector<Arrangement> out;
    for (auto& [sha, a] : by_sha) out.push_back(std::move(a));
    return out;
}

std::vector<ObservableId> observable_ids(const std::vector<double>& depths) {
    std::vector<ObservableId> ids;
    for (const double d : depths)
        for (const char* n : {"reached", "mean_dx", "var_dx", "alpha2", "t_mean"}) ids.push_back({n, format_double(d)});
    for (std::size_t d = 0; d + 1 < depths.size(); ++d)
        ids.push_back({"v_y", format_double(depths[d]) + "-" + format_double(depths[d + 1])});
    for (const char* n : {"mean_dx", "var_dx", "alpha2"}) ids.push_back({n, "exit"});
    for (const char* n : {"trapped_fraction", "t_exit_mean", "t_exit_var", "D_eff", "beta", "l_x", "var_dx_0", "v_y_fit",
                          "D_x"})
        ids.push_back({n, "-"});
    return ids;
}

PowerFit fit_power(const std::vector<double>& y, const std::vector<double>& v) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int n = 0;
    for (std::size_t i = 0; i < y.size() && i < v.size(); ++i) {
        if (!(std::isfinite(v[i]) && v[i] > 0 && y[i] > 0)) continue;
        const double lx = std::log(y[i]), ly = std::log(v[i]);
        sx += lx, sy += ly, sxx += lx * lx, sxy += lx * ly, ++n;
    }
    const double den = n * sxx - sx * sx;
    if (n < 2 || den <= 0) return {k_nan, k_nan};
    const double beta = (n * sxy - sx * sy) / den;
    const double c = (sy - beta * sx) / n;
    return {std::exp(c) / 2, beta};
}

LineFit fit_line(const std::vector<double>& x, const std::vector<double>& y) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int n = 0;
    for (std::size_t i = 0; i < x.size() && i < y.size(); ++i) {
        if (!(std::isfinite(x[i]) && std::isfinite(y[i]))) continue;
        sx += x[i], sy += y[i], sxx += x[i] * x[i], sxy += x[i] * y[i], ++n;
    }
    const double den = n * sxx - sx * sx;
    if (n < 2 || den <= 0) return {k_nan, k_nan};
    const double slope = (n * sxy - sx * sy) / den;
    return {(sy - slope * sx) / n, slope};
}

std::vector<double> observables(const std::vector<const Arrangement*>& arr,
                                const std::vector<std::vector<std::uint32_t>>& idx, double fit_min_depth) {
    if (arr.empty()) throw std::runtime_error("observables: no arrangements");
    const std::vector<double>& depths = arr.front()->depths;
    const std::size_t nd = depths.size();
    const std::size_t ncol = 2 * nd + 2;
    std::vector<Pooled> pooled(ncol);
    std::vector<double> reached_sum(nd, 0.0);
    double trapped_sum = 0;
    for (std::size_t m = 0; m < arr.size(); ++m) {
        const Arrangement& a = *arr[m];
        const auto& ix = idx[m];
        if (ix.empty()) throw std::runtime_error("observables: an arrangement without trajectories");
        double trapped = 0;
        for (const auto i : ix) trapped += a.trapped[i];
        trapped_sum += trapped / static_cast<double>(ix.size());
        for (std::size_t c = 0; c < ncol; ++c) {
            Sums s;
            const auto& col = a.values[c];
            for (const auto i : ix)
                if (std::isfinite(col[i])) s.add(col[i]);
            pooled[c].add(s);
            if (c < nd) reached_sum[c] += s.n / static_cast<double>(ix.size());
        }
    }
    const double M = static_cast<double>(arr.size());
    std::vector<double> out;
    std::vector<double> var_depth(nd);
    for (std::size_t d = 0; d < nd; ++d) {
        var_depth[d] = pooled[d].var();
        out.insert(out.end(),
                   {reached_sum[d] / M, pooled[d].mean(), var_depth[d], pooled[d].alpha2(), pooled[nd + 2 + d].mean()});
    }
    for (std::size_t d = 0; d + 1 < nd; ++d) {
        const double dt = pooled[nd + 3 + d].mean() - pooled[nd + 2 + d].mean();
        out.push_back(dt > 0 ? (depths[d + 1] - depths[d]) / dt : k_nan);
    }
    out.insert(out.end(), {pooled[nd].mean(), pooled[nd].var(), pooled[nd].alpha2()});
    std::vector<double> fy, fv, ft;
    for (std::size_t d = 0; d < nd; ++d)
        if (depths[d] >= fit_min_depth)
            fy.push_back(depths[d]), fv.push_back(var_depth[d]), ft.push_back(pooled[nd + 2 + d].mean());
    const PowerFit fit = fit_power(fy, fv);
    const LineFit lin = fit_line(fy, fv);
    const LineFit tl = fit_line(fy, ft);
    const double v_fit = tl.slope > 0 ? 1.0 / tl.slope : k_nan;
    out.insert(out.end(), {trapped_sum / M, pooled[nd + 1].mean(), pooled[nd + 1].var(), fit.D, fit.beta, lin.slope,
                           lin.intercept, v_fit, lin.slope * v_fit / 2});
    return out;
}

StatsResult analyze(const std::vector<Arrangement>& arr, const StatsOptions& opt) {
    if (arr.empty()) throw std::runtime_error("analyze: no arrangements");
    if (opt.bootstrap < 2 || opt.inner < 2) throw std::runtime_error("analyze: at least 2 bootstrap replicates");
    if (!(opt.confidence > 0 && opt.confidence < 1)) throw std::runtime_error("analyze: confidence must be in (0, 1)");
    const std::size_t M = arr.size();
    const auto ids = observable_ids(arr.front().depths);
    const std::size_t K = ids.size();

    StatsResult res;
    res.M = M;
    std::vector<const Arrangement*> all_arr;
    std::vector<std::vector<std::uint32_t>> all_idx;
    for (const auto& a : arr) {
        all_arr.push_back(&a);
        all_idx.push_back(all_indices(a.size()));
        res.n_total += a.size();
    }
    res.n_mean = static_cast<double>(res.n_total) / static_cast<double>(M);
    const std::vector<double> est = observables(all_arr, all_idx, opt.fit_min_depth);

    Rng rng(opt.seed);

    // Per-arrangement values and their sampling variance (inner bootstrap over trajectories).
    std::vector<std::vector<double>> o_m(K), within_m(K);
    for (std::size_t m = 0; m < M; ++m) {
        const std::vector<const Arrangement*> one{&arr[m]};
        const auto om = observables(one, {all_idx[m]}, opt.fit_min_depth);
        std::vector<std::vector<double>> rep(K);
        for (int b = 0; b < opt.inner; ++b) {
            const auto ob = observables(one, {draw_indices(rng, arr[m].size())}, opt.fit_min_depth);
            for (std::size_t k = 0; k < K; ++k) rep[k].push_back(ob[k]);
        }
        ArrangementResult ar{arr[m].sha256_body, arr[m].size(), om, {}};
        for (std::size_t k = 0; k < K; ++k) {
            o_m[k].push_back(om[k]);
            within_m[k].push_back(finite_var(rep[k]));
            ar.sampling_var.push_back(within_m[k].back());
        }
        res.per_arrangement.push_back(std::move(ar));
    }

    // Nested bootstrap: arrangements, then trajectories inside each drawn arrangement.
    std::vector<std::vector<double>> boot(K);
    for (int b = 0; b < opt.bootstrap; ++b) {
        std::vector<const Arrangement*> ba(M);
        std::vector<std::vector<std::uint32_t>> bi(M);
        for (std::size_t j = 0; j < M; ++j) {
            const auto m = rng.below(M);
            ba[j] = &arr[m];
            bi[j] = draw_indices(rng, arr[m].size());
        }
        const auto ob = observables(ba, bi, opt.fit_min_depth);
        for (std::size_t k = 0; k < K; ++k) boot[k].push_back(ob[k]);
    }

    const double tail = (1 - opt.confidence) / 2;
    for (std::size_t k = 0; k < K; ++k) {
        ObservableResult r{};
        r.id = ids[k];
        r.estimate = est[k];
        std::vector<double> sorted;
        for (const double x : boot[k])
            if (std::isfinite(x)) sorted.push_back(x);
        std::sort(sorted.begin(), sorted.end());
        r.ci_lo = quantile(sorted, tail);
        r.ci_hi = quantile(sorted, 1 - tail);
        r.se = std::sqrt(finite_var(boot[k]));
        // Sampling variance of o_m, and the per-trajectory within variance n_m * that.
        std::vector<double> scaled;
        for (std::size_t m = 0; m < M; ++m) scaled.push_back(within_m[k][m] * static_cast<double>(arr[m].size()));
        const double noise = finite_mean(within_m[k]);
        r.var_within = finite_mean(scaled);
        if (M >= 2) {
            r.var_between = std::max(0.0, finite_var(o_m[k]) - noise);
            const double Md = static_cast<double>(M);
            const double total = r.var_between / Md + r.var_within / (Md * res.n_mean);
            r.between_share = total > 0 ? (r.var_between / Md) / total : k_nan;
        } else {
            r.var_between = k_nan;
            r.between_share = k_nan;
        }
        res.obs.push_back(r);
    }
    return res;
}

}  // namespace hg
