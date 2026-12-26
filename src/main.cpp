/// \file main.cpp
/// \brief hyperGalton2D: granular flow through obstacle arrangements (Box2D 3.2).
///
///   hyperGalton2D params.in            run a simulation
///   hyperGalton2D --check params.in    validate parameters and obstacle file, print the effective
///                                      parameters, and exit without simulating
///   hyperGalton2D --calibrate params.in
///                                      tabulate the effective grain-obstacle restitution
///   hyperGalton2D --version | --help

#include <exception>
#include <filesystem>
#include <format>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include <chrono>
#include <fstream>

#include "board_builder.hpp"
#include "calibration.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "progress.hpp"
#include "sha256.hpp"
#include "simulation.hpp"
#include "static_shapes.hpp"
#include "version.hpp"

namespace {

void print_help() {
    std::cout << "Usage: hyperGalton2D [--check | --calibrate | --calibrate-grains] <params file>\n"
                 "       hyperGalton2D --version | --help\n\n"
                 "  --check   validate the parameter file and the obstacle file it names, print the\n"
                 "            effective parameters and exit without simulating\n"
                 "  --calibrate-grains  the same for two grains (the first two species, or two equal grains),\n"
                 "            with restitution_grain and friction_grain\n"
                 "  --calibrate  tabulate the effective grain-obstacle restitution against impact\n"
                 "            speed, with the solver settings of the file and the obstacle radius\n"
                 "            of its obstacle file\n\n"
                 "Reduced units: grain diameter d = 1, gravity g = 1, grain mass m = 1.\n"
                 "See README.md and examples/params.in for the parameter keys.\n";
}

void print_version() {
    std::cout << std::format("hyperGalton2D {} (git {}), Box2D {}\n", hg::program_version(), hg::git_hash(),
                             hg::box2d_version());
}

/// The obstacle file path is relative to the parameter file, unless it is absolute.
std::string resolve_obstacle_path(const hg::Params& p) {
    const std::filesystem::path obs(p.obstacle_file);
    if (obs.is_absolute()) return obs.string();
    return (std::filesystem::path(p.params_file).parent_path() / obs).lexically_normal().string();
}

/// Header lines that identify a run: program, Box2D, parameters and their hash.
std::string provenance(const hg::Params& p) {
    std::string s;
    s += std::format("# program: hyperGalton2D {}\n# git: {}\n# box2d: {}\n", hg::program_version(), hg::git_hash(),
                     hg::box2d_version());
    s += std::format("# params_file: {}\n# params_sha256: {}\n", p.params_file, hg::sha256_hex(hg::dump_params(p)));
    return s;
}

std::string geometry_summary(const hg::Geometry& g) {
    return std::format("# exit zone: y in [0, {:.6g})\n# obstacle band: y in [{:.6g}, {:.6g})\n"
                       "# entry zone: y in [{:.6g}, {:.6g}), injection at y = {:.6g}\n# ghost margin: {:.6g}\n",
                       g.band_bottom, g.band_bottom, g.band_top, g.band_top, g.top, g.y_inject, g.ghost_margin);
}

/// Same rule for the static-shapes file.
std::string resolve_shapes_path(const hg::Params& p) {
    const std::filesystem::path f(*p.shapes_file);
    if (f.is_absolute()) return f.string();
    return (std::filesystem::path(p.params_file).parent_path() / f).lexically_normal().string();
}

int run_simulation(const hg::Params& p, const hg::Obstacles& obs, const hg::StaticShapes* shapes) {
    namespace fs = std::filesystem;
    const fs::path out_dir(p.output.output_dir);
    fs::create_directories(out_dir);
    const fs::path frames = out_dir / "frames";
    if (p.output.frame_interval > 0) fs::create_directories(frames);

    const auto t0 = std::chrono::steady_clock::now();
    hg::DiluteRun run(p, obs, shapes);
    std::ofstream log(out_dir / p.output.log_file);
    const auto both = [&](const std::string& line) {
        std::cerr << line;
        log << line;
        log.flush();
    };
    both(provenance(p));
    log << hg::dump_params(p);
    both(geometry_summary(run.board().geometry()));
    both(std::format("# obstacles: {} (+{} ghost images)\n", run.board().n_obstacles(), run.board().n_ghosts()));
    if (shapes)
        both(std::format("# static shapes: {} ({} gate), sha256_body {}, bins {}\n", shapes->shapes.size(), shapes->n_gate(), shapes->sha256_body,
                         shapes->n_bins()));

    int frame = 0;
    const auto write_frame = [&](const hg::DiluteRun& r) {
        r.write_frame((frames / std::format("frm_{:06d}.xy", frame++)).string());
    };
    if (p.output.frame_interval > 0) write_frame(run);
    const int n = p.n_grains;
    hg::ProgressGate progress(n);
    const hg::RunSummary s = run.run([&](const hg::DiluteRun& r) {
        if (p.output.frame_interval > 0 && r.steps() % p.output.frame_interval == 0) write_frame(r);
        if (progress.due(r.finished(), r.active())) {
            both(std::format("t = {:.3f}: {} of {} grains done, {} inside\n", r.time(), r.finished(), n, r.active()));
        }
    });
    if (p.output.frame_interval > 0 && s.steps % p.output.frame_interval != 0) write_frame(run);

    hg::write_trajectories((out_dir / p.output.trajectory_file).string(), run, p, obs, provenance(p));
    if (p.output.trap_file)
        hg::write_trap_visits((out_dir / *p.output.trap_file).string(), run, p, obs, provenance(p));
    if (p.output.collision_file)
        hg::write_collisions((out_dir / *p.output.collision_file).string(), run, p, obs, provenance(p));
    if (p.output.bins_file) hg::write_bins((out_dir / *p.output.bins_file).string(), run, p, obs, provenance(p));
    if (p.output.state_file) hg::write_state((out_dir / *p.output.state_file).string(), run, p, obs, provenance(p));
    if (!s.stop.empty()) both(std::format("# stop: {} (fed {} of {})\n", s.stop, s.fed, p.n_grains));
    if (shapes && p.hopper_fill)
        both(std::format("# hopper: gate removed at t = {:.3f} (largest grain speed {:.3g}), {} shape(s)\n", s.t_release, s.release_max_speed, s.gate_removed));
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    both(std::format("# done: {} steps, t = {:.3f}, exited {}, trapped {}, wraps {} (forced {}), frames {}, "
                     "wall time {:.2f} s\n",
                     s.steps, s.t_end, s.exited, s.trapped, s.wraps, s.forced_wraps, frame, wall));
    return 0;
}

std::string obstacle_summary(const hg::Obstacles& o) {
    std::string s;
    const auto kv = [&](const char* k, const std::string& v) { s += std::format("# {}: {}\n", k, v); };
    kv("obstacle_class", o.cls);
    kv("obstacle_mode", o.mode);
    kv("obstacle_generator", o.generator + " " + o.generator_version);
    kv("obstacle_sha256_body", o.sha256_body);
    kv("Lx", std::format("{}", o.Lx));
    kv("Ly", std::format("{}", o.Ly));
    kv("boundary", hg::to_string(o.boundary));
    kv("n_obstacles", std::to_string(o.points.size()));
    kv("rho_O", std::format("{}", o.rho_O));
    kv("a", std::format("{:.6g}", o.spacing()));
    kv("R", std::format("{}", o.R));
    kv("d_min", std::format("{}", o.d_min));
    kv("gamma", std::format("{:.6g}", o.free_gap()));
    if (const auto k = o.kappa()) kv("kappa", std::format("{:.6g}", *k));
    return s;
}

}  // namespace

int main(int argc, char** argv) {
    const std::vector<std::string> args(argv + 1, argv + argc);
    bool check = false, calibrate = false, calibrate_grains = false;
    std::string params_file;
    for (const auto& a : args) {
        if (a == "--help" || a == "-h") { print_help(); return 0; }
        if (a == "--version") { print_version(); return 0; }
        if (a == "--check") { check = true; continue; }
        if (a == "--calibrate") { calibrate = true; continue; }
        if (a == "--calibrate-grains") { calibrate_grains = true; continue; }
        if (a.starts_with("-")) { std::cerr << "hyperGalton2D: unknown option '" << a << "'\n"; return 2; }
        if (!params_file.empty()) { std::cerr << "hyperGalton2D: more than one parameter file\n"; return 2; }
        params_file = a;
    }
    if (params_file.empty()) { print_help(); return 2; }

    try {
        hg::check_box2d_version();
        const hg::Params p = hg::read_params(params_file);
        const hg::Obstacles obs = hg::read_obstacles(resolve_obstacle_path(p));
        for (const auto& w : obs.warnings) std::cerr << "warning: " << obs.source << ": " << w << '\n';
        std::optional<hg::StaticShapes> shapes;
        if (p.shapes_file) {
            shapes = hg::read_static_shapes(resolve_shapes_path(p));
            hg::check_against_obstacles(*shapes, obs);
        }

        if (calibrate) {
            const std::vector<double> speeds = {0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0};
            std::cout << hg::restitution_table(p, obs.R, speeds, {0.0, 0.5});
            return 0;
        }
        if (calibrate_grains) {
            if (!p.grain) throw std::runtime_error("--calibrate-grains needs restitution_grain and friction_grain");
            const auto species = hg::species_list(p);
            const std::vector<double> speeds = {0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0};
            const auto& a = species.front();
            const auto& b = species.size() > 1 ? species[1] : species.front();
            std::cout << hg::grain_restitution_table(p, a, b, speeds, {0.0, 0.5});
            return 0;
        }
        if (check) {
            // The same construction as the run (world box of the shapes, gate / hopper_fill rule, bins_file and counting line, injection
            // clearance), so that a configuration that --check accepts cannot fail at the start of the run. The run is discarded.
            { const hg::DiluteRun probe(p, obs, shapes ? &*shapes : nullptr); }
            std::cout << std::format("# hyperGalton2D {} (git {}), Box2D {}\n", hg::program_version(),
                                     hg::git_hash(), hg::box2d_version())
                      << "# Effective parameters (" << params_file << ")\n"
                      << "# params_sha256: " << hg::sha256_hex(hg::dump_params(p)) << '\n'
                      << hg::dump_params(p) << "# Obstacle file (" << obs.source << ")\n"
                      << obstacle_summary(obs);
            std::cout << geometry_summary(hg::make_geometry(p, obs));
            if (shapes)
                std::cout << std::format("# Static shapes file ({})\n# shapes: {} ({} gate)\n# sha256_body: {}\n# bins: {}\n", shapes->source, shapes->shapes.size(),
                                         shapes->n_gate(), shapes->sha256_body, shapes->n_bins());
            return 0;
        }
        return run_simulation(p, obs, shapes ? &*shapes : nullptr);
    } catch (const std::exception& e) {
        std::cerr << "hyperGalton2D: error: " << e.what() << '\n';
        return 1;
    }
}
