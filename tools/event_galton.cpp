// event_galton: event-driven single-particle model of Bruno et al. (2003) on a hyperGalton2D
// board (src/event_driven.hpp). Reads the same parameter and obstacle files as hyperGalton2D and
// writes the trajectory file (and, if collision_file is set, the collision record) in its format,
// so that galton_stats and scripts/g1_collisions.py analyse both alike. Diagnostic, no Box2D.

#include <chrono>
#include <exception>
#include <filesystem>
#include <format>
#include <iostream>
#include <string>

#include "event_driven.hpp"
#include "git_version.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "sha256.hpp"
#include "text.hpp"

namespace {

void usage(std::ostream& os) {
    os << "Usage: event_galton [options] PARAMS\n"
          "Event-driven single-particle model of Bruno et al. (2003): no rotation, instantaneous collisions\n"
          "v' = -e_n v_n n + e_t v_t t with the obstacles, free flight under gravity in between. Uses the\n"
          "geometry, injection, sample depths, max_time and output keys of PARAMS (the contact and solver\n"
          "keys are ignored). Writes trajectory_file and, if set, collision_file in output_dir.\n"
          "Options:\n"
          "  --en E        normal restitution (default 0.35)\n"
          "  --et T        fraction of the tangential velocity kept, in [-1, 1] (default 0.7; negative\n"
          "                reverses it, the rough-sphere convention v_t' = -beta v_t with beta = -T)\n"
          "  --v-stick V   normal speed below which the grain slides on the obstacle, in [1e-6, 1e-2]\n"
          "                (default 1e-5; smaller bounces are below the double resolution)\n"
          "  --help, --version\n";
}

std::string resolve_obstacle_path(const hg::Params& p) {
    const std::filesystem::path obs(p.obstacle_file);
    if (obs.is_absolute()) return obs.string();
    return (std::filesystem::path(p.params_file).parent_path() / obs).lexically_normal().string();
}

}  // namespace

int main(int argc, char** argv) {
    try {
        hg::EventModel m;
        std::string params_file;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            const auto number = [&](double lo, double hi) {
                if (i + 1 >= argc) throw std::runtime_error(a + ": missing value");
                const auto v = hg::parse_double(argv[++i]);
                if (!v || !(*v >= lo && *v <= hi)) throw std::runtime_error(std::format("{}: expected a number in [{}, {}]", a, lo, hi));
                return *v;
            };
            if (a == "--help") {
                usage(std::cout);
                return 0;
            } else if (a == "--version") {
                std::cout << std::format("event_galton {} (git {})\n", HG_VERSION, HG_GIT_HASH);
                return 0;
            } else if (a == "--en") {
                m.e_n = number(0.0, 1.0);
            } else if (a == "--et") {
                m.e_t = number(-1.0, 1.0);
            } else if (a == "--v-stick") {
                m.v_stick = number(1e-6, 1e-2);
            } else if (a.starts_with("--")) {
                throw std::runtime_error(a + ": unknown option");
            } else if (params_file.empty()) {
                params_file = a;
            } else {
                throw std::runtime_error(a + ": only one parameter file");
            }
        }
        if (params_file.empty()) {
            usage(std::cerr);
            return 2;
        }
        const hg::Params p = hg::read_params(params_file);
        const hg::Obstacles obs = hg::read_obstacles(resolve_obstacle_path(p));
        const std::string provenance =
            std::format("# program: event_galton {}\n# git: {}\n# box2d: none\n# params_file: {}\n# params_sha256: {}\n",
                        HG_VERSION, HG_GIT_HASH, p.params_file, hg::sha256_hex(hg::dump_params(p)));

        const auto t0 = std::chrono::steady_clock::now();
        const hg::EventRun run = hg::run_event_driven(p, obs, m, p.output.collision_file.has_value());
        const std::filesystem::path out_dir(p.output.output_dir);
        std::filesystem::create_directories(out_dir);
        hg::write_event_trajectories((out_dir / p.output.trajectory_file).string(), run, p, obs, m, provenance);
        if (p.output.collision_file)
            hg::write_event_collisions((out_dir / *p.output.collision_file).string(), run, p, obs, m, provenance);
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const hg::EventSummary& s = run.summary;
        std::cout << provenance
                  << std::format("# done: e_n {}, e_t {}, exited {}, trapped {}, collisions {}, slides {}, overlaps {}, "
                                 "t_end {:.3f}, wall time {:.2f} s\n",
                                 hg::format_double(m.e_n), hg::format_double(m.e_t), s.exited, s.trapped, s.collisions,
                                 s.slides, s.overlaps, s.t_end, wall);
        if (s.overlaps > 0) {
            std::cerr << std::format("event_galton: {} flights ended inside an obstacle\n", s.overlaps);
            return 1;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "event_galton: " << e.what() << '\n';
        return 1;
    }
}
