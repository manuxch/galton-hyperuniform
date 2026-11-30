// make_fluid: non-hyperuniform control of a stealthy pattern. An equilibrium fluid on the torus
// whose g(r) matches the reference patterns up to r_cut, fitted by iterative Boltzmann inversion
// (src/matched_fluid.hpp). Writes an obstacle file of class "fluid" and, optionally, the potential,
// which later realizations reuse without refitting.
//
//   make_fluid --reference REF.obs [--reference REF2.obs ...] --output OUT.obs [options]
//   make_fluid --reference REF.obs --potential POT.txt --seed S --output OUT.obs

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "git_version.hpp"
#include "matched_fluid.hpp"
#include "obstacles_io.hpp"
#include "sha256.hpp"
#include "text.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: make_fluid --reference REF.obs [--reference ...] --output OUT.obs [options]\n"
          "Equilibrium fluid with the g(r) of the reference patterns up to r_cut (hard core 2R, pair\n"
          "potential fitted by iterative Boltzmann inversion on the torus): the non-hyperuniform\n"
          "control of a stealthy pattern. The references fix Lx, Ly, the number of points and R.\n"
          "Options:\n"
          "  --rcut A          cut-off of the potential, in mean spacings a (default 3)\n"
          "  --bins N          bins per mean spacing (default 40)\n"
          "  --iterations N    IBI iterations (default 40)\n"
          "  --sweeps N        equilibration sweeps per iteration (default 200)\n"
          "  --samples N       g(r) samples per iteration (default 40)\n"
          "  --between N       sweeps between samples (default 5)\n"
          "  --chains N        independent chains in parallel threads (default: hardware threads)\n"
          "  --alpha X         IBI mixing, or fraction of the Newton step with --imc (default 0.5)\n"
          "  --imc             inverse Monte Carlo (Newton steps on the pair counts) instead of IBI\n"
          "  --ridge X         IMC regularisation, relative to each bin's variance (default 0.05)\n"
          "  --u-max U         cap of |u| in kT, also u where the reference has g = 0 (default 40)\n"
          "  --final-sweeps N  sweeps from a fresh start before writing the pattern (default 2000)\n"
          "  --potential FILE  use this potential instead of fitting one\n"
          "  --start FILE      start the fit from this potential (resampled to the bins of the fit)\n"
          "  --potential-out FILE  write the fitted potential\n"
          "  --seed S          seed of the written pattern (default 1; the fit uses S + 1000003)\n"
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

void log_step(const hg::IbiStep& s) {
    std::cerr << std::format("IBI {:3d}: rms(g - g_ref) = {:.4f}, max = {:.4f}, acceptance {:.2f}\n", s.iteration, s.rms,
                             s.max_abs, s.acceptance);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::vector<std::string> refs;
        std::string output, pot_in, pot_out, start, created = today();
        double rcut_a = 3.0, alpha = 0.5;
        int bins = 40, final_sweeps = 2000;
        hg::IbiOptions opt;
        bool chains_given = false;
        std::uint64_t seed = 1;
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
            const auto count = [&]() {
                const auto v = hg::parse_int(value());
                if (!v || *v < 1 || *v > 10'000'000) throw std::runtime_error(a + ": expected a positive integer");
                return static_cast<int>(*v);
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--version") {
                std::cout << std::format("make_fluid {} (git {})\n", HG_VERSION, HG_GIT_HASH);
                return 0;
            } else if (a == "--reference") {
                refs.push_back(value());
            } else if (a == "--output") {
                output = value();
            } else if (a == "--rcut") {
                rcut_a = positive();
            } else if (a == "--bins") {
                bins = count();
            } else if (a == "--iterations") {
                opt.iterations = count();
            } else if (a == "--sweeps") {
                opt.equilibration_sweeps = count();
            } else if (a == "--samples") {
                opt.samples = count();
            } else if (a == "--chains") {
                opt.chains = count();
                chains_given = true;
            } else if (a == "--imc") {
                opt.inverse_mc = true;
            } else if (a == "--ridge") {
                opt.ridge = positive();
            } else if (a == "--between") {
                opt.sweeps_between = count();
            } else if (a == "--alpha") {
                alpha = positive();
            } else if (a == "--u-max") {
                opt.u_max = positive();
            } else if (a == "--final-sweeps") {
                final_sweeps = count();
            } else if (a == "--potential") {
                pot_in = value();
            } else if (a == "--start") {
                start = value();
            } else if (a == "--potential-out") {
                pot_out = value();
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
        if (refs.empty() || output.empty()) {
            usage(std::cerr);
            return 2;
        }
        opt.alpha = alpha;
        if (opt.chains < 1 || !chains_given) opt.chains = std::max(1u, std::thread::hardware_concurrency());

        std::vector<hg::Obstacles> ref;
        for (const auto& r : refs) ref.push_back(hg::read_obstacles(r));
        const hg::Obstacles& o = ref.front();
        for (const auto& r : ref)
            if (r.Lx != o.Lx || r.Ly != o.Ly || r.points.size() != o.points.size() || r.R != o.R)
                throw std::runtime_error(r.source + ": Lx, Ly, n_obstacles and R must be those of " + o.source);
        const int n = static_cast<int>(o.points.size());
        const double a = o.spacing();
        // Hard core just above 2R, so that the written (rounded) coordinates never overlap.
        const double r_core = 2 * o.R * (1 + 1e-7);
        std::string ref_shas;
        for (const auto& r : ref) ref_shas += (ref_shas.empty() ? "" : ",") + r.sha256_body;

        hg::PairPotential pot;
        std::string fit_note;
        if (!pot_in.empty()) {
            pot = hg::potential_from_text(slurp(pot_in), pot_in);
            if (pot.r_core < 2 * o.R) throw std::runtime_error(pot_in + ": its core is below 2R of the references");
            fit_note = "potential from " + std::filesystem::path(pot_in).filename().string() + " (sha256 " + hg::sha256_hex(slurp(pot_in)).substr(0, 16) + ")";
        } else {
            const double dr = a / bins;
            const double r_cut = dr * std::round(rcut_a * bins);
            const auto g_ref = hg::reference_g(ref, dr, r_cut);
            if (!start.empty()) {
                // Resampled at the centres of the bins of this fit.
                const auto s0 = hg::potential_from_text(slurp(start), start);
                opt.u_start.resize(g_ref.size());
                for (std::size_t k = 0; k < g_ref.size(); ++k)
                    opt.u_start[k] = s0.at(std::max(s0.r_core, dr * (static_cast<double>(k) + 0.5)));
            }
            const auto fit = hg::fit_potential(o.Lx, o.Ly, n, r_core, dr, g_ref, opt, seed + 1000003, log_step);
            pot = fit.pot;
            const auto& last = fit.history.back();
            fit_note = std::format("{} {} iterations, rms(g - g_ref) {:.4f}, max {:.4f}", opt.inverse_mc ? "IMC" : "IBI", last.iteration, last.rms,
                                   last.max_abs);
            if (!pot_out.empty()) {
                std::string h = std::format("# program: make_fluid {}\n# git: {}\n# reference_sha256_body: {}\n", HG_VERSION,
                                            HG_GIT_HASH, ref_shas);
                h += std::format("# Lx: {}\n# Ly: {}\n# n: {}\n# R: {}\n# r_cut: {:.17g}\n# fit: {}\n", g9(o.Lx), g9(o.Ly), n,
                                 hg::format_double(o.R), pot.r_cut(), fit_note);
                std::ofstream f(pot_out);
                if (!f) throw std::runtime_error(pot_out + ": cannot write");
                f << hg::potential_to_text(pot, h, fit.g_ref, fit.g);
            }
        }

        hg::FluidMC mc(o.Lx, o.Ly, n, pot, seed);
        mc.sweep(final_sweeps);
        std::string body;
        std::vector<hg::Point> pts;
        for (const auto& p : mc.points()) {
            body += g9(p.x) + ' ' + g9(p.y) + '\n';
            pts.push_back({*hg::parse_double(g9(p.x)), *hg::parse_double(g9(p.y))});
        }
        const bool periodic_x = o.boundary == hg::Boundary::PeriodicX;
        const double dmin = hg::min_center_distance(pts, o.Lx, o.Ly, periodic_x);
        std::string h;
        h += "# format: 1\n";
        h += "# generator: hyperGalton2D make_fluid\n";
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
        h += "# reference_sha256_body: " + ref_shas + "\n";
        h += std::format("# r_cut: {}\n", hg::format_double(pot.r_cut()));
        h += std::format("# notes: equilibrium fluid on the torus, g(r) matched to the references up to r_cut = {:.4g} a "
                         "(hard core 2R, {} bins of {:.4g}); {}; {} final sweeps, acceptance {:.2f}\n",
                         pot.r_cut() / a, pot.u.size(), pot.dr, fit_note, final_sweeps, mc.acceptance());
        const std::string file = h + body;
        (void)hg::parse_obstacles(file, "make_fluid output");  // the format's own reader must accept it
        std::ofstream f(output, std::ios::binary);
        if (!f) throw std::runtime_error(output + ": cannot write");
        f << file;
        std::cerr << std::format("{}: {} points, d_min = {:.6g}, sha256_body {}\n", output, n, dmin,
                                 hg::sha256_hex(body).substr(0, 16));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "make_fluid: " << e.what() << '\n';
        return 1;
    }
}
