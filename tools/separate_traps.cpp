// separate_traps: the trap-separated fluid. Starts from a matched-fluid
// pattern (make_fluid) and runs its Monte Carlo again, with the same pair potential plus a penalty on
// close pairs of V-trap sites (src/trap_bias.hpp), so that the traps sit apart as in the stealthy
// pattern while the pair correlation stays that of the fluid as far as the penalty allows.
//
//   separate_traps --input FLUID.obs --potential POT.txt --grain DG --penalty R1:K1[,R2:K2...] --output OUT.obs [options]

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "git_version.hpp"
#include "matched_fluid.hpp"
#include "obstacles_io.hpp"
#include "sha256.hpp"
#include "text.hpp"
#include "trap_bias.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: separate_traps --input FLUID.obs --potential POT.txt --grain DG --penalty R1:K1[,R2:K2...] --output OUT.obs\n"
          "Monte Carlo of the matched fluid (pair potential POT.txt, hard core 2R, on the torus) from the points of\n"
          "FLUID.obs, plus K_m kT for every pair of V-trap sites (grain diameter DG) closer than R_m DG and not\n"
          "closer than R_(m-1) DG. Writes an obstacle file of class fluid.\n"
          "Options:\n"
          "  --block K         kT per passage a trapped grain closes (an obstacle, other than its two holders, with a free gap\n"
          "                    below DG to a grain resting at a trap; default 0)\n"
          "  --triplet K       kT per obstacle, other than the two holders of a trap, with a free gap below DG to a holder\n"
          "                    (a third obstacle that joins the trap to a larger impassable group; default 0)\n"
          "  --narrow K        kT per pair of obstacles with a free gap in [DG, 1.5 DG) (a passage a grain still goes through,\n"
          "                    barely; default 0)\n"
          "  --reward MU       kT subtracted per V trap, to hold the number of traps (default 0)\n"
          "  --sweeps N        Monte Carlo sweeps (default 2000)\n"
          "  --seed S          seed of the Monte Carlo (default 1)\n"
          "  --created DATE    date in the header (default: today)\n"
          "  --help, --version\n";
}

std::string g9(double v) { return std::format("{:.9g}", v); }

std::string today() {
    const auto now = std::chrono::floor<std::chrono::days>(std::chrono::system_clock::now());
    return std::format("{:%F}", std::chrono::year_month_day{now});
}

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error(path + ": cannot read");
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<hg::PenaltyStep> parse_penalty(const std::string& s) {
    std::vector<hg::PenaltyStep> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) {
        const auto colon = item.find(':');
        const auto r = colon == std::string::npos ? std::nullopt : hg::parse_double(item.substr(0, colon));
        const auto k = colon == std::string::npos ? std::nullopt : hg::parse_double(item.substr(colon + 1));
        if (!r || !k || !(*r > 0) || !(*k >= 0)) throw std::runtime_error("--penalty: expected R1:K1[,R2:K2...] with R > 0, K >= 0");
        out.push_back({*r, *k});
    }
    if (out.empty()) throw std::runtime_error("--penalty: empty");
    return out;
}

std::string penalty_text(const std::vector<hg::PenaltyStep>& st) {
    std::string s;
    for (const auto& v : st) s += (s.empty() ? "" : ",") + std::format("{:g}:{:g}", v.r, v.k);
    return s;
}

// Share of trap sites whose nearest other site is closer than r grain diameters.
double share_closer(const std::vector<hg::VTrap>& t, double Lx, double Ly, double r) {
    if (t.size() < 2) return 0.0;
    long n = 0;
    for (std::size_t a = 0; a < t.size(); ++a) {
        double best = 1e300;
        for (std::size_t b = 0; b < t.size(); ++b) {
            if (a == b) continue;
            double dx = t[a].grain.x - t[b].grain.x, dy = t[a].grain.y - t[b].grain.y;
            dx -= Lx * std::round(dx / Lx), dy -= Ly * std::round(dy / Ly);
            best = std::min(best, std::hypot(dx, dy));
        }
        if (best < r) ++n;
    }
    return static_cast<double>(n) / static_cast<double>(t.size());
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::string input, pot_in, output, penalty, created = today();
        double dg = 0.0, reward = 0.0, block = 0.0, triplet = 0.0, narrow = 0.0;
        int sweeps = 2000;
        std::uint64_t seed = 1;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            const auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + ": missing value");
                return argv[++i];
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--version") {
                std::cout << std::format("separate_traps {} (git {})\n", HG_VERSION, HG_GIT_HASH);
                return 0;
            } else if (a == "--input") {
                input = value();
            } else if (a == "--potential") {
                pot_in = value();
            } else if (a == "--grain") {
                const auto v = hg::parse_double(value());
                if (!v || !(*v > 0)) throw std::runtime_error("--grain: expected a positive number");
                dg = *v;
            } else if (a == "--penalty") {
                penalty = value();
            } else if (a == "--block") {
                const auto v = hg::parse_double(value());
                if (!v || !std::isfinite(*v)) throw std::runtime_error("--block: expected a number");
                block = *v;
            } else if (a == "--triplet") {
                const auto v = hg::parse_double(value());
                if (!v || !std::isfinite(*v)) throw std::runtime_error("--triplet: expected a number");
                triplet = *v;
            } else if (a == "--narrow") {
                const auto v = hg::parse_double(value());
                if (!v || !std::isfinite(*v)) throw std::runtime_error("--narrow: expected a number");
                narrow = *v;
            } else if (a == "--reward") {
                const auto v = hg::parse_double(value());
                if (!v || !std::isfinite(*v)) throw std::runtime_error("--reward: expected a number");
                reward = *v;
            } else if (a == "--output") {
                output = value();
            } else if (a == "--sweeps") {
                const auto v = hg::parse_int(value());
                if (!v || *v < 1 || *v > 10'000'000) throw std::runtime_error("--sweeps: expected a positive integer");
                sweeps = static_cast<int>(*v);
            } else if (a == "--seed") {
                const auto v = hg::parse_uint(value());
                if (!v) throw std::runtime_error("--seed: expected a non-negative integer");
                seed = *v;
            } else if (a == "--created") {
                created = value();
            } else {
                throw std::runtime_error(a + ": unknown argument");
            }
        }
        if (input.empty() || pot_in.empty() || output.empty() || penalty.empty() || !(dg > 0)) {
            usage(std::cerr);
            return 2;
        }
        const auto o = hg::read_obstacles(input);
        if (o.cls != "fluid") throw std::runtime_error(input + ": expected a pattern of class fluid");
        const auto steps = parse_penalty(penalty);
        auto pot = hg::potential_from_text(slurp(pot_in), pot_in);
        if (pot.r_core < 2 * o.R) throw std::runtime_error(pot_in + ": its core is below 2R of the input");
        pot.r_core = std::min(pot.r_core, o.d_min);  // the written (rounded) input may sit a hair inside a core above 2R

        hg::FluidMC mc(o.Lx, o.Ly, o.points, pot, seed);
        hg::TrapPairBias bias(mc.points(), o.Lx, o.Ly, o.R, dg, steps, reward, block, triplet, narrow);
        const double block0 = static_cast<double>(bias.total_block()) / static_cast<double>(std::max<std::size_t>(1, bias.traps().size()));
        const double tri0 = static_cast<double>(bias.total_triplet()) / static_cast<double>(std::max<std::size_t>(1, bias.traps().size()));
        const double nar0 = static_cast<double>(bias.total_narrow()) / static_cast<double>(o.points.size());
        const auto t0 = bias.traps();
        mc.sweep(sweeps, &bias);
        const auto t1 = bias.traps_from_scratch(mc.points());
        long b1 = 0;
        for (const auto& v : t1) b1 += bias.block_count(v, mc.points());
        std::cerr << std::format("{}: passages closed per trap {:.4f} -> {:.4f}\n", input, block0,
                                 static_cast<double>(b1) / static_cast<double>(std::max<std::size_t>(1, t1.size())));
        long tr1 = 0;
        for (const auto& v : t1) tr1 += bias.triplet_count(v, mc.points());
        std::cerr << std::format("{}: third obstacles per trap {:.4f} -> {:.4f}\n", input, tri0,
                                 static_cast<double>(tr1) / static_cast<double>(std::max<std::size_t>(1, t1.size())));
        std::cerr << std::format("{}: narrow pairs per obstacle {:.4f} -> {:.4f}\n", input, nar0,
                                 static_cast<double>(bias.narrow_count(mc.points())) / static_cast<double>(o.points.size()));
        std::cerr << std::format("{}: traps {} -> {}; nearest trap closer than 1, 1.5, 2 DG: {:.4f} {:.4f} {:.4f} -> {:.4f} {:.4f} {:.4f}; "
                                 "acceptance {:.2f}\n",
                                 input, t0.size(), t1.size(), share_closer(t0, o.Lx, o.Ly, dg),
                                 share_closer(t0, o.Lx, o.Ly, 1.5 * dg), share_closer(t0, o.Lx, o.Ly, 2 * dg),
                                 share_closer(t1, o.Lx, o.Ly, dg), share_closer(t1, o.Lx, o.Ly, 1.5 * dg),
                                 share_closer(t1, o.Lx, o.Ly, 2 * dg), mc.acceptance());

        std::string body;
        std::vector<hg::Point> pts;
        for (const auto& p : mc.points()) {
            body += g9(p.x) + ' ' + g9(p.y) + '\n';
            pts.push_back({*hg::parse_double(g9(p.x)), *hg::parse_double(g9(p.y))});
        }
        const bool periodic_x = o.boundary == hg::Boundary::PeriodicX;
        const double dmin = hg::min_center_distance(pts, o.Lx, o.Ly, periodic_x);
        const int n = static_cast<int>(pts.size());
        std::string h;
        h += "# format: 1\n";
        h += "# generator: hyperGalton2D separate_traps\n";
        h += std::format("# generator_version: {} (git {})\n", HG_VERSION, HG_GIT_HASH);
        h += "# mode: continuum\n";
        h += "# class: fluid\n";
        h += "# Lx: " + g9(o.Lx) + "\n";
        h += "# Ly: " + g9(o.Ly) + "\n";
        h += "# boundary: " + hg::to_string(o.boundary) + "\n";
        h += std::format("# n_obstacles: {}\n", n);
        h += "# rho_O: " + hg::format_double(n / (o.Lx * o.Ly)) + "\n";
        h += "# R: " + hg::format_double(o.R) + "\n";
        h += "# d_min: " + hg::format_double(dmin) + "\n";
        h += std::format("# seed: {}\n", seed);
        h += "# created: " + created + "\n";
        h += "# sha256_body: " + hg::sha256_hex(body) + "\n";
        h += "# columns: x y\n";
        h += "# start_sha256_body: " + o.sha256_body + "\n";
        if (const auto* r = o.get("reference_sha256_body")) h += "# reference_sha256_body: " + *r + "\n";
        h += std::format("# trap_grain: {:g}\n", dg);
        h += "# trap_penalty: " + penalty_text(steps) + "\n";
        h += std::format("# trap_reward: {:g}\n", reward);
        h += std::format("# trap_block: {:g}\n", block);
        if (triplet != 0.0) h += std::format("# trap_triplet: {:g}\n", triplet);   // absent when 0: files without triplets regenerate unchanged
        if (narrow != 0.0) h += std::format("# trap_narrow: {:g}\n", narrow);      // absent when 0: files without narrow pairs regenerate unchanged
        h += std::format("# notes: trap-separated fluid: Monte Carlo from the start pattern with the potential {} (sha256 {}) plus "
                         "a penalty (kT per pair of V-trap sites closer than r grain diameters, r:kT) {}, {:g} kT less per trap and {:g} kT per passage a trapped grain closes{}{}; {} sweeps, acceptance "
                         "{:.2f}\n",
                         std::filesystem::path(pot_in).filename().string(), hg::sha256_hex(slurp(pot_in)).substr(0, 16), penalty_text(steps), reward, block,
                         triplet != 0.0 ? std::format(" and {:g} kT per third obstacle next to a trap holder", triplet) : std::string(),
                         narrow != 0.0 ? std::format(" and {:g} kT per pair of obstacles with a free gap in [DG, 1.5 DG)", narrow) : std::string(),
                         sweeps, mc.acceptance());
        const std::string file = h + body;
        (void)hg::parse_obstacles(file, "separate_traps output");
        std::ofstream f(output, std::ios::binary);
        if (!f) throw std::runtime_error(output + ": cannot write");
        f << file;
        std::cerr << std::format("{}: {} points, d_min = {:.6g}, sha256_body {}\n", output, n, dmin, hg::sha256_hex(body).substr(0, 16));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "separate_traps: " << e.what() << '\n';
        return 1;
    }
}
