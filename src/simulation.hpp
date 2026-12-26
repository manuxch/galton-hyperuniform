/// \file simulation.hpp
/// \brief The dilute run: inject, step, wrap, absorb, record.
///
/// Each step: Box2D step; grains wrapped into [0, Lx) (periodic_x, deferred while in contact);
/// collisions counted from begin-touch contact events; lateral displacement and time recorded when a
/// grain first goes below each sample depth; a grain whose centre crosses y = 0 is recorded and removed.
/// A grain still inside max_time after its injection is recorded as trapped. All times of a
/// trajectory (t_exit, t_at_<y>) are measured from its injection.
///
/// Dense mode: grains are fed at a constant rate and never removed while inside, so that a trapped grain
/// keeps its place (and supports the grains resting on it). The run ends when the box is empty and all grains are
/// fed, max_time after the last injection ("horizon"), or, with rest_window > 0, once no grain is due and every grain
/// inside has stayed slower than rest_speed for rest_window ("rest"), or, with quiet_window > 0, once all are fed and
/// none has left for quiet_window ("quiet"). The grains inside at the end are trapped.
///
/// Recycling (n_live): the world holds at most n_live grains, in fixed slots; at the end of a step,
/// every slot freed by an exited or trapped grain takes the next grain (next id, next injection
/// abscissa from the same random sequence), at y_inject and at rest. The run ends when all n_grains
/// trajectories are done. Without n_live every grain is injected at t = 0 (one slot each). The
/// grains do not interact in dilute mode, so grain i follows the same trajectory either way, up to
/// the order in which Box2D solves the contacts.
///
/// Static shapes and hopper discharge (optional, off unless the parameters name a shapes file): the extra shapes of the
/// shapes file are built with the board (hyperGalton2D wall material). With hopper_fill the grains are fed as above (rain
/// from the top, all n_grains with n_live = n_grains) while the shapes tagged `gate` close the hopper; hopper_settle_time
/// after the last injection the gate is removed (the time and the largest grain speed at that moment go to the output) and
/// the grains discharge with no further feed. The stop rules of the dense mode (empty, horizon, quiet, rest) apply from the
/// release on; before it only the horizon (no grain fed for max_time: the hopper did not fill) can end the run. If the shapes
/// file declares bins and a counting line, the abscissa and time at which each grain's centre first crosses the line
/// downwards (linear interpolation between steps) and its bin are recorded (Trajectory::bin_entry, ...).
///
/// The lateral displacement is unwrapped: dx = x - x_inject + (number of jumps) * Lx.
///
/// With collision_file set, every contact episode of a grain (from its begin-touch to its end-touch
/// event) is also recorded: the obstacle, the grain state at the start of the step in which the
/// contact began (position, velocity, angular velocity), the state after the step in which it ended,
/// and the normal impulse summed over the episode. Box2D contacts are speculative: a contact
/// "touches" as soon as the gap is below the speculative distance, so an episode with zero impulse
/// is a near miss, not a collision.

#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "board_builder.hpp"
#include "injector.hpp"
#include "obstacles_io.hpp"
#include "params.hpp"
#include "random.hpp"
#include "static_shapes.hpp"
#include "trap_visits.hpp"

namespace hg {

/// One trajectory, as written to the trajectory file.
struct Trajectory {
    int id = 0;
    double x_inject = 0.0;
    double x_exit = 0.0;      ///< In [0, Lx); for a trapped grain, its position when it was trapped
    double dx = 0.0;          ///< Unwrapped lateral displacement at exit (or at the end)
    double t_exit = std::numeric_limits<double>::quiet_NaN();  ///< Since injection; NaN if trapped
    int hits = 0;             ///< Begin-touch contacts with obstacles or walls
    double v_min = std::numeric_limits<double>::infinity();     ///< Smallest speed inside the band
    bool trapped = false;     ///< Still inside max_time after its injection (dense mode: at the end of the run)
    int species = 0;
    double t_inject = 0.0;    ///< Time of the run at injection
    double y_end = 0.0;       ///< Height at exit, or when trapped
    double vx_end = 0.0, vy_end = 0.0;  ///< Velocity at exit, or when trapped
    int bin_entry = -1;       ///< Bin in which the centre first crossed the counting line downwards (-1: never; needs bins)
    double x_cross = std::numeric_limits<double>::quiet_NaN();   ///< Abscissa of that crossing
    double t_cross = std::numeric_limits<double>::quiet_NaN();   ///< Time of the run at that crossing
    std::vector<double> dx_depth;  ///< dx when first below each sample depth (NaN if never)
    std::vector<double> t_depth;   ///< Time since injection when first below each depth (NaN if never)
};

/// One contact episode of a grain, as written to the collision file.
struct ContactEpisode {
    int grain = 0;
    int obstacle = -1;      ///< Index in the obstacle file (ghost images map to their original); -1: wall
    long step_begin = 0;    ///< Step of the run in which the contact began (its begin-touch event)
    long step_end = 0;      ///< Step in which it ended (or the grain left)
    double x = 0.0, y = 0.0;    ///< Grain centre before step_begin; x unwrapped (x - jumps * Lx)
    double rx = 0.0, ry = 0.0;  ///< Grain centre minus obstacle centre (wall: x distance, 0), before step_begin
    double vx_in = 0.0, vy_in = 0.0, w_in = 0.0;     ///< Before step_begin
    double vx_out = 0.0, vy_out = 0.0, w_out = 0.0;  ///< After step_end
    double impulse = 0.0;   ///< Normal impulse summed over the episode (m sqrt(g d))
    double sep_min = std::numeric_limits<double>::infinity();  ///< Smallest manifold separation
    bool complete = false;  ///< false: the grain left (or the run ended) during the contact
};

struct RunSummary {
    long steps = 0;
    long fed = 0;               ///< Grains injected (dense mode)
    long feed_rejected = 0;     ///< Injection attempts at a position that overlapped a grain (dense mode)
    long feed_blocked = 0;      ///< Steps in which a grain was due but no slot was free (dense mode)
    double max_feed_credit = 0.0;  ///< Largest number of grains due but not yet injected (dense mode)
    double t_end = 0.0;
    std::string stop;           ///< Dense mode: why the run ended ("empty", "horizon", "rest" or "quiet")
    int exited = 0;
    int trapped = 0;
    long wraps = 0;
    long forced_wraps = 0;
    double t_release = std::numeric_limits<double>::quiet_NaN();    ///< Hopper fill: time at which the gate was removed (NaN: never)
    double release_max_speed = std::numeric_limits<double>::quiet_NaN();   ///< Largest grain speed at that moment
    int gate_removed = 0;       ///< Hopper fill: number of gate shapes removed
};

class DiluteRun {
public:
    /// `shapes` (optional) is copied. Throws std::runtime_error if it does not fit the obstacle file or the box
    /// (static_shapes.hpp, board_builder.hpp), or if the parameters ask for shapes and none is given (or the reverse).
    DiluteRun(const Params& p, const Obstacles& obs, const StaticShapes* shapes = nullptr);

    /// Advances one step. Returns false when the run is over.
    bool step();
    /// Runs to the end, calling `on_step` after every step (may be empty).
    RunSummary run(const std::function<void(const DiluteRun&)>& on_step = {});

    /// Finished trajectories (exited, plus trapped ones once the run is over), in exit order.
    [[nodiscard]] const std::vector<Trajectory>& trajectories() const { return done_; }
    /// Recorded contact episodes (only with collision_file), in order of their end.
    [[nodiscard]] const std::vector<ContactEpisode>& collisions() const { return collisions_; }
    /// Recorded trap visits (only with trap_file), or null.
    [[nodiscard]] const TrapVisitRecorder* trap_visits() const { return visits_.get(); }
    [[nodiscard]] const RunSummary& summary() const { return summary_; }
    [[nodiscard]] const Board& board() const { return *board_; }
    /// The static shapes of the run, or null.
    [[nodiscard]] const StaticShapes* shapes() const { return shapes_ ? &*shapes_ : nullptr; }
    /// Hopper fill: true until the gate is removed.
    [[nodiscard]] bool filling() const { return filling_; }
    [[nodiscard]] double time() const { return static_cast<double>(summary_.steps) * p_.solver.time_step; }
    [[nodiscard]] long steps() const { return summary_.steps; }
    [[nodiscard]] int active() const { return active_; }
    /// Trajectories finished so far (exited or trapped).
    [[nodiscard]] int finished() const { return summary_.exited + summary_.trapped; }

    /// Dense mode: puts a grain of species `species` at (x, y) with velocity (vx, vy) in a free slot, as the next
    /// id (for scripted scenes and tests). Returns its slot, or -1 if none is free or all n_grains are injected.
    long inject_grain(double x, double y, double vx = 0.0, double vy = 0.0);
    /// Position and velocity of the grain in `slot`, or false if the slot is empty.
    [[nodiscard]] bool grain_state(std::size_t slot, double& x, double& y, double& vx, double& vy) const;

    /// Writes a frame for granular_render: obstacles (type 7, grey), grains (type 1, blue; a grain
    /// across the periodic edge is drawn on both sides), and lines for y = 0, the band and the x edges.
    void write_frame(const std::string& path) const;

private:
    struct Live {
        Grain grain;
        b2BodyId image = b2_nullBodyId;  ///< Periodic image near an x edge (dense mode), or null
        bool alive = true;
        long step0 = 0;  ///< Step count at injection
        long jumps = 0;  ///< Net number of +Lx jumps (negative for -Lx)
        Trajectory traj;
        // State at the start of the current step (collision record only)
        double x0 = 0.0, y0 = 0.0, vx0 = 0.0, vy0 = 0.0, w0 = 0.0;
        long jumps0 = 0;
        // Counting line (bins only): position at the end of the previous step
        double px = 0.0, py = 0.0;
        bool have_prev = false;
    };
    struct OpenContact {
        ContactEpisode c;
        b2ContactId contact;
    };

    void inject(std::size_t slot);  ///< Puts the next grain into a free slot
    void feed();                    ///< Dense mode: injects the grains that are due
    void sync_images();             ///< Dense mode: periodic images of the grains near the x edges
    [[nodiscard]] bool free_at(double x, double y, double radius) const;  ///< No grain overlaps a disc there
    void finish(Live& g, bool trapped);
    void end_dense(const char* reason);   ///< Dense mode: records the grains inside as trapped and ends the run
    [[nodiscard]] double age(const Live& g) const {
        return static_cast<double>(summary_.steps - g.step0) * p_.solver.time_step;
    }
    void begin_contact(std::size_t grain, b2ShapeId other, b2ContactId contact);
    void end_contact(std::size_t grain, b2ShapeId other);
    void close_contacts(std::size_t grain);  ///< Closes, as incomplete, the open episodes of a leaving grain
    void accumulate_contacts();
    void release_gate();            ///< Hopper fill: removes the gate and ends the filling phase

    Params p_;
    std::vector<Species> species_;   ///< species_list(p_)
    Obstacles obs_;
    std::optional<StaticShapes> shapes_;
    std::unique_ptr<Board> board_;
    Rng rng_;
    std::vector<Live> grains_;  ///< One per slot (n_live, or n_grains without recycling)
    int next_id_ = 0;           ///< Id of the next grain to inject
    std::vector<Trajectory> done_;
    bool log_collisions_ = false;
    std::unique_ptr<TrapVisitRecorder> visits_;  ///< Only with trap_file
    std::map<std::pair<std::size_t, std::int32_t>, OpenContact> open_;  ///< Key: grain slot, other shape's index
    std::vector<ContactEpisode> collisions_;
    RunSummary summary_;
    int active_ = 0;
    long max_steps_ = 0;
    bool dense_ = false;
    double credit_ = 1.0;       ///< Dense mode: grains due (the first enters at t = 0)
    long last_feed_step_ = 0;   ///< Dense mode: step count at the last injection
    long last_exit_step_ = 0;   ///< Dense mode: step count at the last exit
    long rest_steps_ = 0;       ///< Dense mode: consecutive steps with every grain inside at rest and none due
    bool ended_ = false;
    bool filling_ = false;      ///< Hopper fill: the gate is still closed
    long settle_steps_ = 0;     ///< Hopper fill: steps from the last injection to the release
    double count_line_ = 0.0;   ///< World height of the counting line (bins only)
};

/// Text file of trajectories: a commented header with provenance, then one row per trajectory.
void write_trajectories(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                        const std::string& provenance);

/// Text file of the final state of every grain: the same provenance header, then one row per grain (id order).
void write_state(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                 const std::string& provenance);

/// Text file of the bins of every grain (needs the shapes file with bins and a counting line): the same provenance header, the
/// bin edges, then one row per grain (id order): `id bin_entry x_cross t_cross bin_rest x_rest y_rest trapped`. bin_entry is the bin
/// of the abscissa at which the centre first crossed the counting line downwards (-1: never); bin_rest the bin of the final
/// abscissa if the grain ends below the line (-1: it ends above it, i.e. still in the hopper or the pin field).
void write_bins(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs, const std::string& provenance);

/// Text file of the trap visits: the same provenance header, the trap sites, then one row per visit.
void write_trap_visits(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                       const std::string& provenance);

/// Text file of contact episodes: the same provenance header, then one row per episode.
void write_collisions(const std::string& path, const DiluteRun& run, const Params& p, const Obstacles& obs,
                      const std::string& provenance);

}  // namespace hg
