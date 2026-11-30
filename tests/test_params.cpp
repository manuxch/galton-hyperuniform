// Parameter reader: accepts the canonical file, rejects malformed ones with an explicit message,
// and dump_params round-trips.
#include <filesystem>
#include <fstream>
#include <string>

#include "check.hpp"
#include "params.hpp"

namespace fs = std::filesystem;

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_params <canonical params.in> <data dir>\n";
        return 2;
    }
    const std::string canonical = argv[1];
    const fs::path data = argv[2];

    // The canonical file is accepted.
    hg::Params p;
    try {
        p = hg::read_params(canonical);
    } catch (const std::exception& e) {
        std::cerr << "canonical file rejected: " << e.what() << '\n';
        return 1;
    }
    CHECK(p.mode == hg::Mode::Dilute);
    CHECK(p.n_grains == 1000);
    CHECK(p.seed == 1729);
    CHECK(p.obstacle.restitution == 0.5);
    CHECK(p.obstacle.friction == 0.3);
    CHECK(p.wall.restitution == 0.5);  // defaults to the obstacle values
    CHECK(!p.grain);
    CHECK(p.sample_depths.size() == 3 && p.sample_depths[2] == 8.0);
    CHECK(p.solver.sub_steps == 4);
    CHECK(p.solver.restitution_threshold == 0.01);

    // dump_params -> read_params gives the same dump.
    const fs::path tmp = fs::temp_directory_path() / "hg_test_params_roundtrip.in";
    {
        std::ofstream out(tmp);
        out << hg::dump_params(p);
    }
    const hg::Params q = hg::read_params(tmp.string());
    CHECK(hg::dump_params(q) == hg::dump_params(p));
    // The optional collision file appears in the dump only when set, and round-trips.
    CHECK(!p.output.collision_file);
    CHECK(hg::dump_params(p).find("collision_file") == std::string::npos);
    {
        hg::Params c = p;
        c.output.collision_file = "collisions.dat";
        {
            std::ofstream out(tmp);
            out << hg::dump_params(c);
        }
        const hg::Params r = hg::read_params(tmp.string());
        CHECK(r.output.collision_file && *r.output.collision_file == "collisions.dat");
        CHECK(hg::dump_params(r) == hg::dump_params(c));
    }
    // One source per species: set only when given, and round-trips.
    CHECK(hg::dump_params(p).find("species_injection_x") == std::string::npos);
    {
        hg::Params c = p;
        c.species_diameter = {1.0, 0.6};
        c.species_mass = {1.0, 0.36};
        c.species_fraction = {1.0, 1.0};
        c.species_injection_x = {150.0, 160.0};
        c.injection_spread = 1.0;
        {
            std::ofstream out(tmp);
            out << hg::dump_params(c);
        }
        const hg::Params r = hg::read_params(tmp.string());
        CHECK(r.species_injection_x.size() == 2 && r.species_injection_x[1] == 160.0 && r.injection_spread == 1.0);
        CHECK(hg::dump_params(r) == hg::dump_params(c));
    }
    fs::remove(tmp);

    // Each malformed file is rejected with a message that names the problem.
    const auto bad = [&](const char* file, const char* fragment) {
        expect_error(file, fragment, [&] { (void)hg::read_params((data / file).string()); });
    };
    bad("bad_unknown_key.in", "unknown key 'n_grain'");
    bad("bad_repeated_key.in", "key 'seed' repeated");
    bad("bad_missing_required.in", "required key 'restitution_threshold' is missing");
    bad("bad_type.in", "n_grains: expected an integer");
    bad("bad_range.in", "restitution_obstacle: must be in [0, 1]");
    bad("bad_no_colon.in", "expected 'key: value'");
    bad("bad_dense_without_grain.in", "mode dense requires restitution_grain");
    bad("bad_half_pair.in", "'restitution_wall' and 'friction_wall' must be given together");
    bad("bad_depths.in", "depths must be strictly increasing");
    bad("bad_enum.in", "expected 'dilute' or 'dense'");
    bad("bad_spread_without_x.in", "'injection_spread' requires 'injection_x'");
    bad("bad_n_live.in", "n_live (11) exceeds n_grains (10)");
    bad("bad_rest_dilute.in", "rest_speed and rest_window are for dense mode");
    bad("bad_quiet_dilute.in", "quiet_window is for dense mode");
    bad("bad_species_inject_count.in", "species_injection_x needs species_diameter and one entry per species");
    bad("bad_species_inject_with_x.in", "'injection_x' and 'species_injection_x' exclude each other");
    expect_error("missing file", "cannot open", [&] { (void)hg::read_params((data / "nonexistent.in").string()); });

    return report("params");
}
