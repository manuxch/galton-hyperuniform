// Effective grain-obstacle restitution in Box2D, with the solver settings of the canonical
// parameter file. This is the most important test of the contact model: the measured
// restitution must equal the prescribed one within 2 % over the speed range of the simulation.
#include <cmath>
#include <cstdint>
#include <format>
#include <utility>

#include "calibration.hpp"
#include "check.hpp"
#include "contact_model.hpp"
#include "params.hpp"

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: test_restitution <params.in>\n";
        return 2;
    }
    const hg::Params base = hg::read_params(argv[1]);
    const double R = 0.2;
    const double threshold = base.solver.restitution_threshold;

    // Mixing rules: every contact takes the value of the partner that is not a grain.
    using M = hg::Material;
    const auto id = [](M m) { return static_cast<std::uint64_t>(m); };
    CHECK(hg::mix_restitution(0.9f, id(M::Grain), 0.4f, id(M::Obstacle)) == 0.4f);
    CHECK(hg::mix_restitution(0.4f, id(M::Wall), 0.9f, id(M::Grain)) == 0.4f);
    CHECK(hg::mix_restitution(0.7f, id(M::Grain), 0.7f, id(M::Grain)) == 0.7f);
    CHECK(hg::mix_friction(0.1f, id(M::Grain), 0.6f, id(M::Obstacle)) == 0.6f);

    for (const double e : {0.3, 0.5, 0.9}) {
        hg::Params p = base;
        p.obstacle.restitution = e;

        // Head-on impacts above the threshold: exact.
        for (const double v : {3.0 * threshold, 0.1, 1.0, 3.0, 10.0}) {
            const auto c = hg::measure_collision(p, R, v, 0.0);
            CHECK(c.separated);
            if (std::abs(c.e_normal / e - 1.0) > 1e-3) {
                ++g_failures;
                std::cerr << std::format("head-on e = {}, v = {}: measured {}\n", e, v, c.e_normal);
            }
        }
        // Along Box2D's own contact normal the prescribed value is applied exactly, at any angle.
        for (const double b : {0.3, 0.6, 0.9}) {
            const auto c = hg::measure_collision(p, R, 1.0, b);
            CHECK(std::abs(c.e_solver / e - 1.0) < 1e-4);
        }
        // Acceptance criterion: beam-averaged restitution within 2 % (it is ~0.5 % with length_units_per_meter 0.1).
        for (const double v : {0.1, 1.0, 5.0}) {
            const double eb = hg::beam_restitution(p, R, v);
            if (std::abs(eb / e - 1.0) > 0.02) {
                ++g_failures;
                std::cerr << std::format("beam e = {}, v = {}: measured {} ({:+.2f} %)\n", e, v, eb, 100.0 * (eb / e - 1.0));
            }
        }
    }

    // Below restitution_threshold a head-on collision does not bounce: the grain stops on the
    // obstacle. This is Box2D's documented behaviour, and the reason the threshold is a parameter.
    {
        const auto c = hg::measure_collision(base, R, 0.5 * threshold, 0.0);
        CHECK(!c.separated);
        CHECK(std::abs(c.e_normal) < 1e-3);
    }

    // Grain-grain collisions (dense mode): the prescribed restitution is applied exactly along the line of centres above the
    // threshold, also between grains of different size and mass, with the momentum conserved; the beam average is within 2 %.
    {
        hg::Species big, small;
        small.diameter = 0.6;
        small.mass = 0.3;
        for (const double e : {0.3, 0.5, 0.9}) {
            hg::Params p = base;
            p.grain = hg::ContactPair{e, 0.3};
            for (const double v : {3.0 * threshold, 0.1, 1.0, 3.0, 10.0}) {
                for (const auto& pair : {std::pair{big, big}, std::pair{big, small}, std::pair{small, big}}) {
                    const auto c = hg::measure_grain_collision(p, pair.first, pair.second, v, 0.0);
                    CHECK(c.separated);
                    CHECK(std::abs(c.e_normal / e - 1.0) < 1e-3);
                    CHECK(c.momentum_error < 1e-5);
                }
            }
            for (const double v : {0.1, 1.0, 5.0}) {
                const double eb = hg::grain_beam_restitution(p, big, big, v);
                if (std::abs(eb / e - 1.0) > 0.02) {
                    ++g_failures;
                    std::cerr << std::format("grain beam e = {}, v = {}: measured {}\n", e, v, eb);
                }
            }
        }
        // Below the threshold a head-on grain-grain collision does not bounce either.
        hg::Params p = base;
        p.grain = hg::ContactPair{0.5, 0.3};
        CHECK(!hg::measure_grain_collision(p, big, big, 0.5 * threshold, 0.0).separated);
    }

    return report("restitution");
}
