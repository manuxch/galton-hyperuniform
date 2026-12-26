/// \file params.hpp
/// \brief Simulation parameters, read from a strict "key: value" file.
///
/// File format (the same convention as the group's other simulators and as the header of the
/// obstacle files):
///   - one "key: value" pair per line; blank lines are ignored;
///   - '#' starts a comment that runs to the end of the line;
///   - keys are case-sensitive, lowercase with underscores;
///   - numbers use the C locale.
///
/// Reading is strict: an unknown or repeated key, a malformed or out-of-range value, or a missing
/// required key throws std::runtime_error with the file name and line number. The canonical,
/// fully commented example is examples/params.in; README.md lists every key.
///
/// All lengths are in reduced units: grain diameter d = 1, gravity g = 1, grain mass m = 1.

#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "trajectory_io.hpp"

namespace hg {

/// Simulation protocol.
enum class Mode {
    Dilute,  ///< Grains do not interact with each other
    Dense    ///< Grains interact
};

/// Contact coefficients of a grain against one kind of partner. Box2D mixes the coefficients of the
/// two shapes in contact; hyperGalton2D replaces that rule with explicit per-pair values.
struct ContactPair {
    double restitution = 0.0;
    double friction = 0.0;
};

/// Box2D solver settings that change the energy of a collision. They are parameters, never
/// constants in the code. Defaults are Box2D's own, except two that
/// are required because Box2D's defaults are wrong for this problem:
///   - restitution_threshold: Box2D's default (1 length unit per second) is a large speed in reduced
///     units, and below it a collision does not bounce at all;
///   - length_units_per_meter: it scales Box2D's linear slop (0.005 x units) and hence the
///     speculative contact distance. At 1, the contact normal is tilted by up to ~2 degrees and the
///     beam-averaged effective restitution is 4 % too high; 0.1 brings it below 0.5 %
///     (see `hyperGalton2D --calibrate`).
struct SolverParams {
    double time_step = 0.0;               ///< dt, in units of sqrt(d/g)
    int sub_steps = 0;                    ///< Box2D substeps per step
    double restitution_threshold = -1.0;  ///< Below this normal speed there is no bounce
    double length_units_per_meter = -1.0; ///< b2SetLengthUnitsPerMeter: scales the linear slop
    int restitution_iterations = 2;
    bool restitution_propagation = false;
    double contact_hertz = 30.0;
    double contact_damping_ratio = 10.0;
    double contact_speed = 3.0;           ///< Cap on the overlap-recovery speed
    double maximum_linear_speed = 400.0;
    bool continuous = true;               ///< Continuous collision detection
    int workers = 1;                      ///< Box2D worker threads
};

/// Outputs of a run.
struct OutputParams {
    std::string output_dir = ".";
    std::string log_file = "log.out";
    std::string trajectory_file = "trajectories.dat";
    TrajectoryFormat trajectory_format = TrajectoryFormat::Text;  ///< text, or columnar (compact)
    int frame_interval = 0;  ///< Steps between .xy frames; 0 = no frames
    /// Per-collision record (one row per grain-obstacle or grain-wall contact episode); none if
    /// unset. Diagnostic output: it can be large.
    std::optional<std::string> collision_file;
    /// Record of the visits of grains to the V traps of the arrangement (one row per visit); none if
    /// unset. A visit is a grain centre within trap_radius of a trap's rest point.
    std::optional<std::string> trap_file;
    double trap_radius = 1.5;  ///< Radius of the visit disc around a trap site, in grain diameters
    /// Final state of every grain (one row per grain: species, injection time, exited or trapped, position and
    /// velocity at exit or at the end of the run); none if unset.
    std::optional<std::string> state_file;
    /// Entry bin and bin at rest of every grain (one row per grain), from the bins declared by the static-shapes file;
    /// none if unset. Needs shapes_file with bin_edges.
    std::optional<std::string> bins_file;
};

/// All parameters of a run.
struct Params {
    std::string params_file;  ///< File the parameters were read from

    std::string obstacle_file;
    Mode mode = Mode::Dilute;
    int n_grains = 0;
    std::uint64_t seed = 0;
    /// Recycling: at most n_live grains are in the world at once; each one that exits (or is
    /// trapped) is replaced at the top by the next, until n_grains trajectories are done. 0: all
    /// n_grains at once (no recycling). In dilute mode the grains do not interact, so recycling
    /// changes the cost of a run, not its statistics.
    int n_live = 0;
    /// Dilute mode: residence-time limit of each grain, in units of sqrt(d/g): a grain still inside max_time
    /// after its injection is recorded as trapped and removed. Without recycling, the run's time limit.
    /// Dense mode: the run ends max_time after the last injection (grains are never removed while inside, so
    /// that a trapped grain keeps supporting the grains on it); the grains still inside then are trapped.
    double max_time = 0.0;

    /// Obstacle-free zones above and below the obstacle band, in mean obstacle spacings
    /// a = rho_O^(-1/2). At least 5a is advised so that statistics are taken in the
    /// stationary regime.
    double entry_zone = 5.0;
    double exit_zone = 5.0;

    /// Point injection: every grain starts at x = injection_x + u, u uniform in
    /// [-injection_spread, injection_spread] (reduced modulo Lx), as in the single-particle
    /// experiments of Bruno et al. (2003), released from the centre of a feeding box with a
    /// scatter of about d/2. Without injection_x, x is uniform in [0, Lx).
    std::optional<double> injection_x;
    double injection_spread = 0.5;
    /// One point source per species (two-source mixing): grains of species s start at species_injection_x[s] + u, u uniform in
    /// [-injection_spread, injection_spread]. One entry per species; excludes injection_x. Empty: injection_x or uniform.
    std::vector<double> species_injection_x;

    /// Dense mode: constant-flux feeding. Grains are injected at the top, at rest, at this rate per
    /// unit time and per unit width (grains / (tau d)), at the injection x (uniform, or injection_x +- spread), at
    /// the first free position. The first grain enters at t = 0. n_grains is the total fed; n_live caps the grains in
    /// the world (required). Required in dense mode and invalid in dilute mode.
    std::optional<double> feed_rate;
    /// Dense mode: the run also ends once no grain is due (all fed, or every slot full) and every grain inside has
    /// moved slower than rest_speed (in sqrt(g d)) for rest_window time units. rest_window = 0: never (the run
    /// lasts max_time after the last injection).
    double rest_speed = 1e-3;
    double rest_window = 0.0;
    /// Dense mode: the run also ends once all grains are fed and none has left for quiet_window time units (after the
    /// last injection or the last exit). 0: never.
    double quiet_window = 0.0;

    /// Species of grain: diameters in d, masses in units of the reference grain and the share of
    /// each in the feed (normalised when used). Empty: one species, d = 1 and m = 1. All three lists have one
    /// entry per species once any is given (mass and fraction default to 1 each). The species of a grain follows
    /// from its id (species.hpp).
    std::vector<double> species_diameter, species_mass, species_fraction;
    /// Contact coefficients of each species. species_restitution / species_friction: its
    /// contacts with obstacles (and walls); species_restitution_grain / species_friction_grain: with grains, where the
    /// value of a pair of species is the mean of the two. Each pair of lists is given together or not at all; unset: the
    /// obstacle and grain values of the run. Friction up to 2 (the pair value is stored with 16 bits).
    std::vector<double> species_restitution, species_friction, species_restitution_grain, species_friction_grain;

    /// Depths below the top of the obstacle band, in d, at which the lateral displacement of each
    /// trajectory is recorded. Strictly increasing.
    std::vector<double> sample_depths;

    /// Extra static shapes (hopper, walls, dividers; format examples/static-shapes-format.md), optional. A relative path is
    /// taken relative to the parameter file. They use the wall contact coefficients. Needs the obstacle file's boundary
    /// walls_x. Unset: nothing is added and the run is the same as without this feature.
    std::optional<std::string> shapes_file;
    /// Dense mode, with shapes_file: the shapes tagged `gate` close the hopper while the n_grains grains are fed (rain from the
    /// top at feed_rate, n_live = n_grains) and settle for hopper_settle_time after the last one; then the gate is removed and the
    /// grains discharge. No grain is ever added after that (no re-injection).
    bool hopper_fill = false;
    double hopper_settle_time = 20.0;

    ContactPair obstacle;  ///< Grain against obstacle
    ContactPair wall;      ///< Grain against side wall (walls_x only); defaults to `obstacle`
    std::optional<ContactPair> grain;  ///< Grain against grain (dense mode; required there)
    double rolling_resistance = 0.0;
    /// Drag of the front and back plates of a quasi-2D board on each grain, as Box2D body damping:
    /// dv/dt = -plate_damping v and domega/dt = -plate_angular_damping omega (rates in 1/tau).
    /// Box2D applies it per substep h as v <- v / (1 + h gamma). Zero: no plates.
    double plate_damping = 0.0;
    double plate_angular_damping = 0.0;

    SolverParams solver;
    OutputParams output;
};

/// Reads and validates a parameter file. Throws std::runtime_error on any error.
[[nodiscard]] Params read_params(const std::string& path);

/// Effective parameters as a "key: value" file: every key, including defaults. Reading the result
/// back gives the same parameters.
[[nodiscard]] std::string dump_params(const Params& p);

[[nodiscard]] std::string to_string(Mode m);

}  // namespace hg
