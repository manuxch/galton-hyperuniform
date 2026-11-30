// array_stats: structural statistics of an obstacle file (no Box2D). See README.md
// ("Analysis: array_stats") and src/array_structure.hpp.
//
//   array_stats [options] FILE

#include <algorithm>
#include <cmath>
#include <exception>
#include <format>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

#include "array_structure.hpp"
#include "git_version.hpp"
#include "obstacles_io.hpp"
#include "text.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: array_stats [options] FILE\n"
          "Structural statistics of an obstacle file: nearest neighbours, free gaps, V traps and voids\n"
          "(the geometry the grains see: periodic in x, open in y), and S(k), number variance and g(r).\n"
          "Lengths in grain diameters. Options:\n"
          "  --grain D[,D...]   grain diameters for passages, V traps and accessible area (default 1)\n"
          "  --gap-max G        largest free gap in the gap histogram (default 2)\n"
          "  --gap-bin W        bin width of the gap histogram (default 0.05)\n"
          "  --voids N          random points for the void distribution and the accessible area, kept a\n"
          "                   mean spacing away from open edges (default 100000)\n"
          "  --kmax K           largest |k| for S(k) (default 4 K of the header, or 8 pi / a)\n"
          "  --radii N          window radii for the number variance, from a to min(Lx, Ly)/4 (default 20)\n"
          "  --windows N        windows per radius (default 2000)\n"
          "  --gr-rmax R        g(r) up to R mean spacings (default 5, capped to fit the box)\n"
          "  --periodic-y auto|yes|no  S(k), number variance and g(r) on a box periodic in y too\n"
          "                   (auto: yes for files of hyperuniform2D, make_fluid and perturbed lattices of\n"
          "                   make_lattice, generated on the torus)\n"
          "  --seed S           seed of the random points (default 1)\n"
          "  --trap-sites       also list the V traps: rest point of the grain (block trap_sites)\n"
          "  --output FILE      write to FILE instead of standard output\n"
          "  --help, --version\n";
}

double f(auto v) { return static_cast<double>(v); }

std::string num(double v) { return std::isfinite(v) ? std::format("{:.9g}", v) : std::string("nan"); }

std::vector<double> parse_list(const std::string& s, const std::string& opt) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) {
        const auto v = hg::parse_double(item);
        if (!v || !(*v > 0)) throw std::runtime_error(opt + ": expected positive numbers separated by commas");
        out.push_back(*v);
    }
    if (out.empty()) throw std::runtime_error(opt + ": empty list");
    return out;
}

double quantile(const std::vector<double>& sorted, double q) {
    if (sorted.empty()) return std::nan("");
    const double pos = q * static_cast<double>(sorted.size() - 1);
    const auto lo = static_cast<std::size_t>(std::floor(pos));
    const std::size_t hi = std::min(lo + 1, sorted.size() - 1);
    return sorted[lo] + (pos - static_cast<double>(lo)) * (sorted[hi] - sorted[lo]);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::vector<double> grains{1.0};
        double gap_max = 2.0, gap_bin = 0.05, gr_rmax_a = 5.0;
        double kmax = 0.0;
        int voids = 100000, n_radii = 20, windows = 2000;
        std::string periodic_y = "auto", output, path;
        std::uint64_t seed = 1;
        bool list_sites = false;
        std::string command = "array_stats";
        for (int i = 1; i < argc; ++i) command += std::string(" ") + argv[i];
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            const auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + ": missing value");
                return argv[++i];
            };
            const auto positive = [&]() {
                const auto v = hg::parse_double(value());
                if (!v || !(*v > 0)) throw std::runtime_error(a + ": expected a positive number");
                return *v;
            };
            const auto count = [&](long long lo) {
                const auto v = hg::parse_int(value());
                if (!v || *v < lo || *v > 100'000'000) throw std::runtime_error(std::format("{}: expected an integer >= {}", a, lo));
                return static_cast<int>(*v);
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--version") {
                std::cout << std::format("array_stats {} (git {})\n", HG_VERSION, HG_GIT_HASH);
                return 0;
            } else if (a == "--grain") {
                grains = parse_list(value(), a);
            } else if (a == "--gap-max") {
                gap_max = positive();
            } else if (a == "--gap-bin") {
                gap_bin = positive();
            } else if (a == "--voids") {
                voids = count(1);
            } else if (a == "--kmax") {
                kmax = positive();
            } else if (a == "--radii") {
                n_radii = count(2);
            } else if (a == "--windows") {
                windows = count(2);
            } else if (a == "--gr-rmax") {
                gr_rmax_a = positive();
            } else if (a == "--periodic-y") {
                periodic_y = value();
                if (periodic_y != "auto" && periodic_y != "yes" && periodic_y != "no")
                    throw std::runtime_error("--periodic-y: expected auto, yes or no");
            } else if (a == "--seed") {
                const auto v = hg::parse_uint(value());
                if (!v) throw std::runtime_error("--seed: expected a non-negative integer");
                seed = *v;
            } else if (a == "--output") {
                output = value();
            } else if (a == "--trap-sites") {
                list_sites = true;
            } else if (a.starts_with("--")) {
                throw std::runtime_error(a + ": unknown option");
            } else if (path.empty()) {
                path = a;
            } else {
                throw std::runtime_error("one obstacle file at a time");
            }
        }
        if (path.empty()) {
            usage(std::cerr);
            return 2;
        }

        const hg::Obstacles o = hg::read_obstacles(path);
        const auto& p = o.points;
        const auto n = static_cast<double>(p.size());
        const double area = o.Lx * o.Ly, a = o.spacing();
        const hg::Box dyn = hg::dynamic_box(o);
        hg::Box spec = dyn;
        spec.periodic_y = periodic_y == "yes" ||
                          (periodic_y == "auto" &&
                           (o.generator == "hyperuniform2D" || o.generator == "hyperGalton2D make_fluid" ||
                            (o.generator == "hyperGalton2D make_lattice" && o.cls == "perturbed")));

        std::ofstream file;
        if (!output.empty()) {
            file.open(output);
            if (!file) throw std::runtime_error(output + ": cannot write");
        }
        std::ostream& out = output.empty() ? std::cout : file;
        const auto kv = [&](const std::string& k, const std::string& v) { out << "# " << k << ": " << v << '\n'; };
        kv("program", std::format("array_stats {}", HG_VERSION));
        kv("git", HG_GIT_HASH);
        kv("command", command);
        kv("obstacle_file", path);
        kv("obstacle_sha256_body", o.sha256_body);
        kv("generator", o.generator + " " + o.generator_version);
        kv("class", o.cls);
        kv("mode", o.mode);
        kv("boundary", hg::to_string(o.boundary));
        kv("n_obstacles", std::to_string(p.size()));
        kv("Lx", num(o.Lx));
        kv("Ly", num(o.Ly));
        kv("rho_O", num(o.rho_O));
        kv("R", num(o.R));
        kv("a", num(a));
        kv("gamma", num(o.free_gap()));
        if (o.K) kv("K", num(*o.K));
        if (o.kappa()) kv("kappa", num(*o.kappa()));
        kv("seed", std::to_string(seed));
        kv("spectral_box", spec.periodic_y ? "periodic in x and y" : "periodic in x only");

        // Nearest neighbours.
        auto nn = hg::nearest_distances(p, dyn);
        std::sort(nn.begin(), nn.end());
        double sum = 0, sum2 = 0;
        for (const double d : nn) sum += d, sum2 += d * d;
        const double nn_mean = sum / n, nn_sd = std::sqrt(std::max(0.0, sum2 / n - nn_mean * nn_mean));
        kv("nn_min", num(nn.front()));
        kv("nn_mean", num(nn_mean));
        kv("nn_sd", num(nn_sd));
        kv("nn_min_over_a", num(nn.front() / a));
        kv("nn_mean_over_a", num(nn_mean / a));
        kv("nn_sd_over_a", num(nn_sd / a));

        // Free gaps, passages and V traps.
        const double gmax_all = std::max(gap_max, *std::max_element(grains.begin(), grains.end()));
        const auto pairs = hg::close_pairs(p, dyn, 2 * o.R + gmax_all);
        // Voids.
        // One mean spacing away from the open edges (the band is open in y).
        const auto vd = hg::void_distances(p, dyn, voids, seed, std::min(a, 0.25 * std::min(o.Lx, o.Ly)));
        kv("void_samples", std::to_string(voids));
        kv("void_max", num(vd.back()));
        kv("pore_max", num(vd.back() - o.R));

        // S(k).
        const double kmax_used = kmax > 0 ? kmax : (o.K ? 4 * *o.K : 8 * std::numbers::pi / a);
        const auto modes = hg::structure_factor(p, spec, kmax_used);
        kv("kmax", num(kmax_used));
        kv("modes", std::to_string(modes.size()));
        if (o.K) {
            long inside = 0;
            double s_sum = 0, s_max = 0;
            for (const auto& m : modes)
                if (m.kx * m.kx + m.ky * m.ky <= *o.K * *o.K) ++inside, s_sum += m.S, s_max = std::max(s_max, m.S);
            kv("mask_modes", std::to_string(inside));
            if (o.n_constrained_modes) kv("mask_modes_header", std::to_string(*o.n_constrained_modes));
            kv("S_mask_mean", num(inside ? s_sum / static_cast<double>(inside) : std::nan("")));
            kv("S_mask_max", num(s_max));
        }

        // Number variance.
        const double rmax = std::min(o.Lx, o.Ly) / 4;
        std::vector<double> radii;
        for (int k = 0; k < n_radii; ++k) radii.push_back(a + (rmax - a) * k / (n_radii - 1));
        const auto nv = hg::number_variance(p, spec, radii, windows, seed + 1);
        {
            double sx = 0, sy = 0, sxx = 0, sxy = 0;
            int m = 0;
            for (const auto& w : nv)
                if (w.variance > 0) {
                    const double x = std::log(w.radius), y = std::log(w.variance);
                    sx += x, sy += y, sxx += x * x, sxy += x * y, ++m;
                }
            kv("alpha_numvar", num(m >= 2 ? (m * sxy - sx * sy) / (m * sxx - sx * sx) : std::nan("")));
        }

        // g(r): r_max capped so that minus sampling keeps reference points and the minimum image holds.
        double gr_rmax = gr_rmax_a * a;
        gr_rmax = std::min(gr_rmax, 0.45 * (spec.periodic_x ? o.Lx : o.Lx / 2 + o.Lx / 2));
        gr_rmax = std::min(gr_rmax, 0.45 * o.Ly);
        const auto gr = hg::pair_correlation(p, spec, gr_rmax, a / 50);
        kv("gr_rmax", num(gr_rmax));

        out << "\n# block: nearest_neighbours\n# columns: r_lo r_hi count pdf\n";
        {
            const double w = a / 100;
            std::vector<long> h(200, 0);
            for (const double d : nn) {
                const auto k = static_cast<std::size_t>(d / w);
                if (k < h.size()) ++h[k];
            }
            for (std::size_t k = 0; k < h.size(); ++k)
                out << std::format("{} {} {} {}\n", num(f(k) * w), num(f(k + 1) * w), h[k], num(f(h[k]) / (n * w)));
        }

        out << "\n# block: gaps\n# columns: gap_lo gap_hi pairs pairs_per_obstacle cumulative_per_obstacle\n";
        {
            const auto nb = static_cast<std::size_t>(std::ceil(gap_max / gap_bin));
            std::vector<long> h(nb, 0);
            for (const auto& c : pairs) {
                const double g = c.distance - 2 * o.R;
                if (g >= 0 && g < gap_max) ++h[std::min(nb - 1, static_cast<std::size_t>(g / gap_bin))];
            }
            long cum = 0;
            for (std::size_t k = 0; k < nb; ++k) {
                cum += h[k];
                out << std::format("{} {} {} {} {}\n", num(f(k) * gap_bin), num(std::min(gap_max, f(k + 1) * gap_bin)), h[k],
                                   num(f(h[k]) / n), num(f(cum) / n));
            }
        }

        out << "\n# block: grains\n# columns: grain passages passages_per_obstacle v_traps v_traps_per_obstacle "
               "v_traps_per_area accessible_fraction\n";
        std::vector<std::pair<double, std::vector<hg::VTrap>>> sites;
        for (const double dg : grains) {
            long passages = 0;
            for (const auto& c : pairs)
                if (c.distance - 2 * o.R < dg) ++passages;
            const auto traps = hg::v_traps(p, dyn, o.R, dg);
            const double reach = o.R + 0.5 * dg;
            const auto free_from = std::lower_bound(vd.begin(), vd.end(), reach);
            const double accessible = static_cast<double>(vd.end() - free_from) / static_cast<double>(vd.size());
            out << std::format("{} {} {} {} {} {} {}\n", num(dg), passages, num(f(passages) / n), traps.size(),
                               num(static_cast<double>(traps.size()) / n), num(static_cast<double>(traps.size()) / area),
                               num(accessible));
            if (list_sites) sites.emplace_back(dg, traps);
        }
        if (list_sites) {
            out << "\n# block: trap_sites\n# columns: grain obstacle_i obstacle_j x y\n";
            for (const auto& [dg, traps] : sites)
                for (const auto& t : traps)
                    out << std::format("{} {} {} {} {}\n", num(dg), t.i, t.j, num(t.grain.x), num(t.grain.y));
        }

        out << "\n# block: voids\n# columns: quantile distance pore_radius\n";
        for (const double q : {0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0}) {
            const double d = quantile(vd, q);
            out << std::format("{} {} {}\n", num(q), num(d), num(d - o.R));
        }

        out << "\n# block: structure_factor\n# columns: k S modes\n";
        {
            const double dk = 2 * std::numbers::pi / std::sqrt(area);
            std::vector<double> ks, ss;
            std::vector<long> cnt;
            for (const auto& m : modes) {
                const double k = std::hypot(m.kx, m.ky);
                const auto b = static_cast<std::size_t>(std::lround(k / dk));
                if (b >= cnt.size()) ks.resize(b + 1, 0), ss.resize(b + 1, 0), cnt.resize(b + 1, 0);
                ks[b] += k, ss[b] += m.S, ++cnt[b];
            }
            for (std::size_t b = 0; b < cnt.size(); ++b)
                if (cnt[b] > 0) out << std::format("{} {} {}\n", num(ks[b] / f(cnt[b])), num(ss[b] / f(cnt[b])), cnt[b]);
        }

        out << "\n# block: number_variance\n# columns: radius mean variance windows\n";
        for (const auto& w : nv) out << std::format("{} {} {} {}\n", num(w.radius), num(w.mean), num(w.variance), w.windows);

        out << "\n# block: pair_correlation\n# columns: r g pairs\n";
        for (const auto& b : gr) out << std::format("{} {} {}\n", num(b.r), num(b.g), b.pairs);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "array_stats: " << e.what() << '\n';
        return 1;
    }
}
