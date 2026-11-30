// Trajectory reader and dilute-mode statistics (dispersion.hpp) against data with known answers.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <string>
#include <vector>

#include "check.hpp"
#include "dispersion.hpp"
#include "random.hpp"
#include "trajectory_io.hpp"

namespace {

namespace fs = std::filesystem;

double gauss(hg::Rng& r) {
    const double u = 1.0 - r.uniform();
    return std::sqrt(-2.0 * std::log(u)) * std::cos(2 * std::numbers::pi * r.uniform());
}

/// Index of an observable in observable_ids order.
std::size_t find(const std::vector<hg::ObservableId>& ids, const std::string& name, const std::string& where) {
    for (std::size_t k = 0; k < ids.size(); ++k)
        if (ids[k].name == name && ids[k].where == where) return k;
    throw std::runtime_error("no observable " + name + " " + where);
}

const std::string k_header =
    "# program: hyperGalton2D 0.1.0\n# git: test\n# box2d: 3.2.0 (double)\n# params_sha256: abc\n"
    "# obstacle_file: x.obs\n";

/// Writes a small trajectory file with depths 2 and 4.
std::string write_file(const fs::path& dir, const std::string& name, const std::string& sha, int seed,
                       const std::vector<std::string>& rows, int n_grains, int exited, int trapped,
                       const std::string& columns = "id x_inject x_exit dx t_exit hits v_min trapped dx_at_2 dx_at_4") {
    const fs::path p = dir / name;
    std::ofstream out(p);
    out << k_header << "# obstacle_sha256_body: " << sha << "\n# seed: " << seed << "\n# n_grains: " << n_grains
        << "\n# exited: " << exited << "\n# trapped: " << trapped << "\n# columns: " << columns << "\n";
    for (const auto& r : rows) out << r << "\n";
    return p.string();
}

void test_fit() {
    const std::vector<double> y{1, 2, 4, 8, 16};
    std::vector<double> v;
    for (const double x : y) v.push_back(2 * 1.5 * std::pow(x, 0.8));
    const auto f = hg::fit_power(y, v);
    CHECK(std::abs(f.D - 1.5) < 1e-12);
    CHECK(std::abs(f.beta - 0.8) < 1e-12);
    CHECK(std::isnan(hg::fit_power({1.0}, {2.0}).beta));
    const auto l = hg::fit_line({1, 2, 3, 4}, {1.5, 3.5, 5.5, 7.5});
    CHECK(std::abs(l.slope - 2) < 1e-12 && std::abs(l.intercept + 0.5) < 1e-12);
    CHECK(std::isnan(hg::fit_line({1.0, 1.0}, {2.0, 3.0}).slope));  // no spread in x
}

void test_reader(const fs::path& dir) {
    const std::vector<std::string> rows{"0 1.5 2.5 1 10.5 3 0.2 0 0.5 0.75",
                                        "1 3.0 2.0 -1 nan 7 0.01 1 -0.5 nan",
                                        "2 4.0 4.5 0.5 12 2 0.3 0 0.25 0.5"};
    const auto f = hg::read_trajectory_file(write_file(dir, "ok.dat", "s1", 1, rows, 3, 2, 1));
    CHECK(f.rows.size() == 3);
    CHECK(f.depths == std::vector<double>({2, 4}));
    CHECK(f.rows[1].trapped && std::isnan(f.rows[1].t_exit) && std::isnan(f.rows[1].dx_depth[1]));
    CHECK(f.get("obstacle_sha256_body") == "s1");

    expect_error("rows vs n_grains", "n_grains is 4", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "e1.dat", "s1", 1, rows, 4, 3, 1));
    });
    expect_error("trapped total", "header says", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "e2.dat", "s1", 1, rows, 3, 3, 0));
    });
    expect_error("repeated id", "repeated", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "e3.dat", "s1", 1, {rows[0], rows[0], rows[2]}, 3, 3, 0));
    });
    expect_error("column names", "expected 'dx'", [&] {
        (void)hg::read_trajectory_file(
            write_file(dir, "e4.dat", "s1", 1, rows, 3, 2, 1, "id x_inject x_exit dy t_exit hits v_min trapped dx_at_2 dx_at_4"));
    });
    expect_error("exited without time", "without t_exit", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "e5.dat", "s1", 1, {"0 1 1 0 nan 1 0.1 0 0 0"}, 1, 1, 0));
    });

    // Times at depth: accepted when consistent, rejected otherwise.
    const std::string tcols = "id x_inject x_exit dx t_exit hits v_min trapped dx_at_2 dx_at_4 t_at_2 t_at_4";
    const std::vector<std::string> trows{"0 1.5 2.5 1 10.5 3 0.2 0 0.5 0.75 6 8",
                                         "1 3.0 2.0 -1 nan 7 0.01 1 -0.5 nan 7 nan",
                                         "2 4.0 4.5 0.5 12 2 0.3 0 0.25 0.5 6.5 6.5"};
    const auto ft = hg::read_trajectory_file(write_file(dir, "t.dat", "s1", 1, trows, 3, 2, 1, tcols));
    CHECK(ft.has_times && ft.rows[0].t_depth == std::vector<double>({6, 8}) && std::isnan(ft.rows[1].t_depth[1]));
    CHECK(!f.has_times && f.rows[0].t_depth.empty());
    expect_error("t_at depth names", "expected 't_at_4'", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "t1.dat", "s1", 1, trows, 3, 2, 1,
                                                  "id x_inject x_exit dx t_exit hits v_min trapped dx_at_2 dx_at_4 t_at_2 t_at_5"));
    });
    expect_error("t_at count", "t_at_ columns for 2 depths", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "t2.dat", "s1", 1, trows, 3, 2, 1,
                                                  "id x_inject x_exit dx t_exit hits v_min trapped dx_at_2 dx_at_4 t_at_2"));
    });
    expect_error("time without displacement", "disagree", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "t3.dat", "s1", 1, {"0 1 1 0 10 1 0.1 0 0 nan 5 6"}, 1, 1, 0, tcols));
    });
    expect_error("time decreasing", "decreases", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "t4.dat", "s1", 1, {"0 1 1 0 10 1 0.1 0 0 0 6 5"}, 1, 1, 0, tcols));
    });
    expect_error("time after exit", "after t_exit", [&] {
        (void)hg::read_trajectory_file(write_file(dir, "t5.dat", "s1", 1, {"0 1 1 0 10 1 0.1 0 0 0 6 11"}, 1, 1, 0, tcols));
    });
    const auto ft2 = hg::read_trajectory_file(write_file(dir, "t6.dat", "s9", 1, trows, 3, 2, 1, tcols));
    expect_error("mixed times", "mixes files", [&] {
        (void)hg::group_arrangements({hg::read_trajectory_file(write_file(dir, "t7.dat", "s8", 1, rows, 3, 2, 1)), ft2});
    });

    // Grouping: two seeds of one arrangement merge; the same seed twice is an error.
    const auto a = hg::read_trajectory_file(write_file(dir, "g1.dat", "s1", 1, rows, 3, 2, 1));
    const auto b = hg::read_trajectory_file(write_file(dir, "g2.dat", "s1", 2, rows, 3, 2, 1));
    const auto c = hg::read_trajectory_file(write_file(dir, "g3.dat", "s2", 1, rows, 3, 2, 1));
    const auto g = hg::group_arrangements({a, b, c});
    CHECK(g.size() == 2);
    CHECK(g[0].size() == 6 && g[1].size() == 3);
    expect_error("duplicate seed", "appears twice", [&] { (void)hg::group_arrangements({a, a}); });
    const auto d = hg::read_trajectory_file(write_file(dir, "g4.dat", "s3", 1, {"0 1 1 0 1 1 0.1 0 0"}, 1, 1, 0,
                                                       "id x_inject x_exit dx t_exit hits v_min trapped dx_at_2"));
    expect_error("depths differ", "depths differ", [&] { (void)hg::group_arrangements({a, d}); });
}

/// M arrangements, n trajectories each; at depth 1 dx = mu_m + N(0, 1), mu_m ~ N(0, sb^2).
std::vector<hg::Arrangement> synthetic(int M, int n, double sb, std::uint64_t seed) {
    hg::Rng r(seed);
    std::vector<hg::Arrangement> out;
    for (int m = 0; m < M; ++m) {
        hg::Arrangement a;
        a.sha256_body = "a" + std::to_string(m);
        a.depths = {1.0, 2.0};
        a.has_times = true;
        a.values.resize(6);
        const double mu = sb * gauss(r);
        for (int i = 0; i < n; ++i) {
            const double x = mu + gauss(r);
            a.values[0].push_back(x);
            a.values[1].push_back(std::sqrt(2.0) * x);  // var doubles from y = 1 to y = 2: beta = 1
            a.values[2].push_back(2.0 * x);
            a.values[3].push_back(10.0 + gauss(r));
            const double t1 = 2.0 + 0.1 * gauss(r);  // reach y = 1 at ~2, then 1 d in exactly 2 (v_y = 0.5)
            a.values[4].push_back(t1);
            a.values[5].push_back(t1 + 2.0);
            a.trapped.push_back(0);
        }
        out.push_back(std::move(a));
    }
    return out;
}

void test_statistics() {
    const double sb = 0.5;
    const auto arr = synthetic(60, 400, sb, 7);
    hg::StatsOptions opt;
    opt.bootstrap = 300;
    opt.inner = 100;
    const auto res = hg::analyze(arr, opt);
    const auto ids = hg::observable_ids({1.0, 2.0});
    CHECK(res.obs.size() == ids.size());
    CHECK(res.M == 60 && res.n_total == 24000);

    const auto& mean1 = res.obs[find(ids, "mean_dx", "1")];
    // Between variance of the mean is sb^2 = 0.25 (relative error ~ sqrt(2/59) = 18 %); within is 1.
    CHECK(std::abs(mean1.var_between - sb * sb) < 0.4 * sb * sb);
    CHECK(std::abs(mean1.var_within - 1.0) < 0.15);
    CHECK(mean1.between_share > 0.9);  // frozen disorder dominates: n sb^2 = 100 >> 1
    CHECK(mean1.ci_lo < mean1.estimate && mean1.estimate < mean1.ci_hi);
    // The nested interval must contain the between-arrangement spread: se ~ sqrt((sb^2 + 1/n) / M).
    const double se_expected = std::sqrt((sb * sb + 1.0 / 400) / 60);
    CHECK(std::abs(mean1.se - se_expected) < 0.35 * se_expected);

    const auto& var1 = res.obs[find(ids, "var_dx", "1")];
    CHECK(std::abs(var1.estimate - (1.0 + sb * sb)) < 0.15);
    const auto& beta = res.obs[find(ids, "beta", "-")];
    CHECK(std::abs(beta.estimate - 1.0) < 1e-9);  // exact by construction
    CHECK(std::abs(res.obs[find(ids, "v_y", "1-2")].estimate - 0.5) < 1e-9);
    // Linear fits, exact by construction: var(2) = 2 var(1), so l_x = var(1) and var_dx_0 = 0;
    // t_mean grows by 2 per unit depth, so v_y_fit = 0.5 and D_x = l_x v_y_fit / 2.
    const double lx = res.obs[find(ids, "l_x", "-")].estimate;
    CHECK(std::abs(lx - var1.estimate) < 1e-9);
    CHECK(std::abs(res.obs[find(ids, "var_dx_0", "-")].estimate) < 1e-9);
    CHECK(std::abs(res.obs[find(ids, "v_y_fit", "-")].estimate - 0.5) < 1e-9);
    CHECK(std::abs(res.obs[find(ids, "D_x", "-")].estimate - lx * 0.25) < 1e-9);
    CHECK(std::abs(res.obs[find(ids, "t_mean", "1")].estimate - 2.0) < 0.01);
    const auto& t = res.obs[find(ids, "t_exit_mean", "-")];
    CHECK(std::abs(t.estimate - 10.0) < 0.05);
    CHECK(res.obs[find(ids, "trapped_fraction", "-")].estimate == 0.0);
    CHECK(std::abs(res.obs[find(ids, "reached", "1")].estimate - 1.0) < 1e-12);

    // Same seed, same result, bit for bit.
    const auto again = hg::analyze(arr, opt);
    CHECK(again.obs[find(ids, "var_dx", "2")].ci_hi == res.obs[find(ids, "var_dx", "2")].ci_hi);

    // One arrangement: no between variance; its per-arrangement value is the pooled estimate.
    const auto one = hg::analyze({arr[0]}, opt);
    CHECK(std::isnan(one.obs[0].var_between) && std::isnan(one.obs[0].between_share));
    CHECK(one.per_arrangement.size() == 1 && one.per_arrangement[0].n == 400);
    for (std::size_t k = 0; k < ids.size(); ++k) {
        const double v = one.per_arrangement[0].value[k], e = one.obs[k].estimate;
        CHECK((std::isnan(v) && std::isnan(e)) || v == e);
    }

    // Per-arrangement table: one entry per arrangement in input order, and the sampling variance of
    // mean_dx at depth 1 is close to 1/n (unit per-trajectory variance).
    CHECK(res.per_arrangement.size() == 60 && res.per_arrangement[5].sha256_body == arr[5].sha256_body);
    const auto k1 = find(ids, "mean_dx", "1");
    double sv = 0;
    for (const auto& a : res.per_arrangement) sv += a.sampling_var[k1] / 60;
    CHECK(std::abs(sv * 400 - 1.0) < 0.15);

    // Equal weights: an arrangement with many more trajectories does not dominate the pooled mean.
    auto big = synthetic(2, 100, 0.0, 3);
    for (auto& x : big[0].values[0]) x += 1.0;  // arrangement 0 shifted by +1
    for (int k = 0; k < 900; ++k) {             // arrangement 1 gets 10 times more trajectories
        for (std::size_t c = 0; c < 6; ++c) big[1].values[c].push_back(big[1].values[c][k % 100]);
        big[1].trapped.push_back(0);
    }
    const auto w = hg::analyze(big, opt);
    const double m0 = w.obs[find(ids, "mean_dx", "1")].estimate;
    double a0 = 0, a1 = 0;
    for (const double x : big[0].values[0]) a0 += x / 100;
    for (const double x : big[1].values[0]) a1 += x / 1000;
    CHECK(std::abs(m0 - (a0 + a1) / 2) < 1e-12);
}

}  // namespace

int main() {
    const fs::path dir = fs::temp_directory_path() / "hg_test_galton_stats";
    fs::create_directories(dir);
    test_fit();
    test_reader(dir);
    test_statistics();
    fs::remove_all(dir);
    return report("galton_stats");
}
