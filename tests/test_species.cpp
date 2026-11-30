// Species of grain (species.hpp): parameter keys, the rule that gives the species of a grain from its id, the
// mass and radius of the bodies, and a dilute run with two species.
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <sstream>
#include <string>

#include <box2d/box2d.h>

#include "board_builder.hpp"
#include "contact_model.hpp"
#include "check.hpp"
#include "injector.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "simulation.hpp"
#include "species.hpp"

namespace fs = std::filesystem;

namespace {

std::string slurp(const std::string& path) {
    std::ifstream in(path);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

hg::Params with(const std::string& canonical, const std::string& extra) {
    const fs::path tmp = fs::temp_directory_path() / "hg_test_species.in";
    {
        std::ofstream out(tmp);
        out << slurp(canonical) << '\n' << extra << '\n';
    }
    const hg::Params p = hg::read_params(tmp.string());
    fs::remove(tmp);
    return p;
}

template <class F>
bool rejected(F&& f, const std::string& fragment) {
    try {
        f();
    } catch (const std::exception& e) {
        return std::string(e.what()).find(fragment) != std::string::npos;
    }
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_species <params.in> <example_obstacles.obs>\n";
        return 2;
    }
    const std::string canonical = argv[1];
    const hg::Params base = hg::read_params(canonical);
    const hg::Obstacles obs = hg::read_obstacles(argv[2]);

    // Default: one species, the reference grain; the dump (and so the parameter hash) is unchanged.
    {
        const auto sp = hg::species_list(base);
        CHECK(sp.size() == 1 && sp[0].diameter == 1.0 && sp[0].mass == 1.0 && sp[0].fraction == 1.0);
        CHECK(sp[0].density() == 4.0 / 3.14159265358979323846);
        CHECK(hg::dump_params(base).find("species") == std::string::npos);
        CHECK(hg::species_of(sp, 12345) == 0);
    }

    // Keys: lists of equal length, masses and shares default to 1, round trip through the dump.
    {
        const hg::Params p = with(canonical, "species_diameter: 1 0.6 0.8\nspecies_fraction: 2 1 1");
        CHECK(p.species_mass.size() == 3 && p.species_mass[1] == 1.0);
        const auto sp = hg::species_list(p);
        CHECK(sp.size() == 3 && std::abs(sp[0].fraction - 0.5) < 1e-15 && std::abs(sp[1].fraction - 0.25) < 1e-15);
        CHECK(std::abs(hg::max_radius(sp) - 0.5) < 1e-15);
        const hg::Params q = with(canonical, hg::dump_params(p).substr(hg::dump_params(p).find("species_diameter")).substr(0, 0) +
                                                 "species_diameter: 1 0.6 0.8\nspecies_mass: 1 1 1\nspecies_fraction: 2 1 1");
        CHECK(hg::dump_params(p) == hg::dump_params(q));
        CHECK(hg::dump_params(p).find("species_diameter: 1 0.6 0.8") != std::string::npos);
        CHECK(rejected([&] { (void)with(canonical, "species_diameter: 1 0.6\nspecies_mass: 1"); }, "same number"));
        CHECK(rejected([&] { (void)with(canonical, "species_mass: 1 2"); }, "need species_diameter"));
        CHECK(rejected([&] { (void)with(canonical, "species_diameter: 1 0"); }, "> 0"));
    }

    // The species of a grain follows from its id: shares met at every n, deterministically.
    {
        const hg::Params p = with(canonical, "species_diameter: 1 0.6 0.8\nspecies_fraction: 5 3 2");
        const auto sp = hg::species_list(p);
        long count[3] = {0, 0, 0};
        double worst = 0.0;
        for (long i = 0; i < 100000; ++i) {
            ++count[hg::species_of(sp, i)];
            if ((i + 1) % 1000 == 0)
                for (int s = 0; s < 3; ++s)
                    worst = std::max(worst, std::abs(static_cast<double>(count[s]) / static_cast<double>(i + 1) - sp[static_cast<std::size_t>(s)].fraction));
        }
        std::cout << std::format("species shares: {} {} {} of 100000, worst deviation {:.4f}\n", count[0], count[1], count[2], worst);
        CHECK(worst < 0.01);
        CHECK(hg::species_of(sp, 17) == hg::species_of(sp, 17));
    }

    // Bodies: radius and mass of each species.
    {
        const hg::Params p = with(canonical, "species_diameter: 1 0.6 2\nspecies_mass: 1 0.3 5");
        const hg::Board b(p, obs);
        const auto sp = hg::species_list(p);
        for (const auto& s : sp) {
            const b2BodyId body = hg::create_grain(b.world(), p, 3.3, b.geometry().top - 1.0, 0.0, 0.0, s);
            b2ShapeId shape;
            b2Body_GetShapes(body, &shape, 1);
            CHECK(std::abs(double(b2Shape_GetCircle(shape).radius) - s.radius()) < 1e-6);
            CHECK(std::abs(double(b2Body_GetMass(body)) / s.mass - 1.0) < 1e-5);
        }
        // The geometry clears the largest grain: the injection height is one radius under the top.
        CHECK(std::abs(b.geometry().top - b.geometry().y_inject - 1.0) < 1e-12);
    }

    // Per-species contact coefficients: keys, and the mixing callbacks (value of the grain against an obstacle, mean of two
    // grains), without Box2D.
    {
        const hg::Params p = with(canonical, "species_diameter: 1 1\nspecies_restitution: 0.8 0.3\nspecies_friction: 0.1 0.5\n"
                                              "species_restitution_grain: 0.2 0.6\nspecies_friction_grain: 0.4 1.2");
        const auto sp = hg::species_list(p);
        CHECK(sp[0].custom && sp[1].index == 1 && sp[1].obstacle.restitution == 0.3 && sp[1].grain.friction == 1.2);
        const auto m0 = hg::grain_material(p, sp[0]), m1 = hg::grain_material(p, sp[1]);
        const auto obst = hg::obstacle_material(p);
        // grain against obstacle: the species value, not the obstacle's
        CHECK(hg::mix_restitution(m0.restitution, m0.userMaterialId, obst.restitution, obst.userMaterialId) == 0.8f);
        CHECK(hg::mix_restitution(obst.restitution, obst.userMaterialId, m1.restitution, m1.userMaterialId) == 0.3f);
        CHECK(hg::mix_friction(m1.friction, m1.userMaterialId, obst.friction, obst.userMaterialId) == 0.5f);
        // grain against grain: the mean of the two grain values (quantised to 16 bits)
        CHECK(std::abs(hg::mix_restitution(m0.restitution, m0.userMaterialId, m1.restitution, m1.userMaterialId) - 0.4f) < 3e-5f);
        CHECK(std::abs(hg::mix_friction(m0.friction, m0.userMaterialId, m1.friction, m1.userMaterialId) - 0.8f) < 6e-5f);
        CHECK(std::abs(hg::mix_restitution(m1.restitution, m1.userMaterialId, m1.restitution, m1.userMaterialId) - 0.6f) < 3e-5f);
        // without species coefficients nothing changes
        const auto d = hg::species_list(with(canonical, "species_diameter: 1 0.6"));
        CHECK(!d[0].custom && hg::grain_material(base, d[0]).userMaterialId == hg::grain_material(base).userMaterialId);
        CHECK(hg::dump_params(p).find("species_restitution_grain: 0.2 0.6") != std::string::npos);
        CHECK(rejected([&] { (void)with(canonical, "species_diameter: 1 1\nspecies_restitution: 0.8 0.3"); }, "given together"));
        CHECK(rejected([&] { (void)with(canonical, "species_diameter: 1 1\nspecies_restitution: 0.8\nspecies_friction: 0.1"); }, "one entry per species"));
        CHECK(rejected([&] { (void)with(canonical, "species_diameter: 1\nspecies_restitution: 1.5\nspecies_friction: 0.1"); }, "[0, 1]"));
        CHECK(rejected([&] { (void)with(canonical, "species_restitution: 0.8\nspecies_friction: 0.1"); }, "need species_diameter"));
    }

    // Runs. One species spelt out equals the default run bit for bit; two species run and say so in the header.
    {
        hg::Params p = base;
        p.n_grains = 30;
        p.max_time = 40.0;
        const fs::path dir = fs::temp_directory_path() / "hg_test_species_run";
        fs::create_directories(dir);
        const auto run = [&](const hg::Params& q, const std::string& name) {
            hg::DiluteRun r(q, obs);
            r.run();
            const std::string path = (dir / name).string();
            hg::write_trajectories(path, r, q, obs, "");
            return slurp(path);
        };
        const std::string a = run(p, "default.dat");
        hg::Params one = p;
        one.species_diameter = {1.0};
        one.species_mass = {1.0};
        one.species_fraction = {1.0};
        const auto body = [](const std::string& t) { return t.substr(t.find("# columns")); };
        CHECK(body(run(one, "one.dat")) == body(a));
        hg::Params two = p;
        two.species_diameter = {1.0, 0.6};
        two.species_mass = {1.0, 0.36};
        two.species_fraction = {1.0, 1.0};
        const std::string t = run(two, "two.dat");
        CHECK(t.find("# species_diameter: 1 0.6") != std::string::npos);
        CHECK(t.find("# n_grains: 30") != std::string::npos);
        // A frame draws each species with its own radius.
        {
            hg::DiluteRun r(two, obs);
            r.write_frame((dir / "frame.xy").string());
            const std::string f = slurp((dir / "frame.xy").string());
            CHECK(f.find(" 0.500000 1\n") != std::string::npos && f.find(" 0.300000 2\n") != std::string::npos);
        }
        // trap_file records one grain size only.
        hg::Params tr = two;
        tr.output.trap_file = "traps.dat";
        CHECK(rejected([&] { hg::DiluteRun r(tr, obs); }, "several species"));
        fs::remove_all(dir);
    }
    return g_failures == 0 ? 0 : 1;
}
