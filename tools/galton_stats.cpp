// galton_stats: dilute-mode observables of many trajectory files, with a nested bootstrap and the
// between/within variance decomposition. No Box2D. See README.md ("Analysis: galton_stats").
//
//   galton_stats [--bootstrap B] [--inner B] [--confidence C] [--seed S] [--fit-min-depth Y]
//                [--output FILE] FILE...

#include <cmath>
#include <cstdlib>
#include <exception>
#include <format>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "dispersion.hpp"
#include "git_version.hpp"
#include "text.hpp"
#include "trajectory_io.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: galton_stats [options] FILE...\n"
          "Dilute-mode observables of trajectory files written by hyperGalton2D. Files with the same\n"
          "obstacle_sha256_body are one arrangement (several seeds); every arrangement has the same weight.\n"
          "Options:\n"
          "  --bootstrap B    replicates of the nested bootstrap (default 1000)\n"
          "  --inner B        replicates of the per-arrangement bootstrap (default 200)\n"
          "  --confidence C   level of the percentile interval (default 0.95)\n"
          "  --seed S         seed of the bootstrap (default 1)\n"
          "  --fit-min-depth Y  fits (var = 2 D_eff y^beta, var = var_dx_0 + l_x y, t = t_0 + y / v_y_fit)\n"
          "                   only over sample depths y >= Y (default: all)\n"
          "  --output FILE    write the table to FILE instead of standard output\n"
          "  --per-arrangement FILE  also write one row per arrangement and observable: its value from all\n"
          "                   its trajectories and the standard error from the inner bootstrap (the input\n"
          "                   of scripts/compare_classes.py)\n"
          "  --help, --version\n";
}

std::string num(double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); }

/// Header value, or "?" if the input file does not have it.
std::string hv(const hg::TrajectoryFile& f, const std::string& key) {
    const auto it = f.header.find(key);
    return it == f.header.end() ? std::string("?") : it->second;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        hg::StatsOptions opt;
        std::string output, per_arrangement;
        std::vector<std::string> paths;
        std::string command = "galton_stats";
        for (int i = 1; i < argc; ++i) command += std::string(" ") + argv[i];
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            const auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + ": missing value");
                return argv[++i];
            };
            const auto positive_int = [&](const std::string& s) {
                const auto v = hg::parse_int(s);
                if (!v || *v < 2 || *v > 1'000'000) throw std::runtime_error(a + ": expected an integer in [2, 1e6]");
                return static_cast<int>(*v);
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--version") {
                std::cout << std::format("galton_stats {} (git {})\n", HG_VERSION, HG_GIT_HASH);
                return 0;
            } else if (a == "--bootstrap") {
                opt.bootstrap = positive_int(value());
            } else if (a == "--inner") {
                opt.inner = positive_int(value());
            } else if (a == "--confidence") {
                const auto v = hg::parse_double(value());
                if (!v || !(*v > 0 && *v < 1)) throw std::runtime_error("--confidence: expected a number in (0, 1)");
                opt.confidence = *v;
            } else if (a == "--seed") {
                const auto v = hg::parse_uint(value());
                if (!v) throw std::runtime_error("--seed: expected a non-negative integer");
                opt.seed = *v;
            } else if (a == "--fit-min-depth") {
                const auto v = hg::parse_double(value());
                if (!v || *v < 0) throw std::runtime_error("--fit-min-depth: expected a non-negative number");
                opt.fit_min_depth = *v;
            } else if (a == "--output") {
                output = value();
            } else if (a == "--per-arrangement") {
                per_arrangement = value();
            } else if (a.starts_with("--")) {
                throw std::runtime_error(a + ": unknown option");
            } else {
                paths.push_back(a);
            }
        }
        if (paths.empty()) {
            usage(std::cerr);
            return 2;
        }

        std::vector<hg::TrajectoryFile> files;
        for (const auto& p : paths) files.push_back(hg::read_trajectory_file(p));
        const auto arrangements = hg::group_arrangements(files);
        const hg::StatsResult res = hg::analyze(arrangements, opt);

        const std::string head = std::format("# program: galton_stats {}\n# git: {}\n# command: {}\n", HG_VERSION,
                                             HG_GIT_HASH, command);
        if (!per_arrangement.empty()) {
            std::ofstream pa(per_arrangement);
            if (!pa) throw std::runtime_error(per_arrangement + ": cannot write");
            pa << head << std::format("# arrangements: {}\n# inner: {}\n# bootstrap_seed: {}\n# fit_min_depth: {}\n",
                                      res.M, opt.inner, opt.seed, hg::format_double(opt.fit_min_depth));
            pa << "# columns: sha256_body n observable where value se\n";
            for (const auto& a : res.per_arrangement)
                for (std::size_t k = 0; k < res.obs.size(); ++k)
                    pa << std::format("{} {} {} {} {} {}\n", a.sha256_body, a.n, res.obs[k].id.name,
                                      res.obs[k].id.where, num(a.value[k]),
                                      num(std::isfinite(a.sampling_var[k]) ? std::sqrt(a.sampling_var[k]) : a.sampling_var[k]));
        }

        std::ofstream file;
        if (!output.empty()) {
            file.open(output);
            if (!file) throw std::runtime_error(output + ": cannot write");
        }
        std::ostream& out = output.empty() ? std::cout : file;
        out << head;
        out << std::format("# bootstrap: {}\n# inner: {}\n# confidence: {}\n# bootstrap_seed: {}\n# fit_min_depth: {}\n",
                           opt.bootstrap, opt.inner, hg::format_double(opt.confidence), opt.seed,
                           hg::format_double(opt.fit_min_depth));
        out << std::format("# arrangements: {}\n# trajectories: {}\n# mean_per_arrangement: {}\n", res.M, res.n_total,
                           num(res.n_mean));
        if (res.M < 2) out << "# warning: one arrangement only; var_between and between_share are undefined\n";
        for (const auto& f : files)
            out << std::format("# input: {} git={} box2d={} params_sha256={} seed={} obstacle_sha256_body={}\n", f.path,
                               hv(f, "git"), hv(f, "box2d"), hv(f, "params_sha256"), hv(f, "seed"),
                               hv(f, "obstacle_sha256_body"));
        out << "# columns: observable where estimate ci_lo ci_hi se var_between var_within between_share\n";
        for (const auto& r : res.obs)
            out << std::format("{} {} {} {} {} {} {} {} {}\n", r.id.name, r.id.where, num(r.estimate), num(r.ci_lo),
                               num(r.ci_hi), num(r.se), num(r.var_between), num(r.var_within), num(r.between_share));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "galton_stats: " << e.what() << '\n';
        return 1;
    }
}
