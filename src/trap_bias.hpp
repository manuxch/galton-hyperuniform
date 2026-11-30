/// \file trap_bias.hpp
/// \brief Penalty on close pairs of V traps, as a MoveBias of the matched-fluid Monte Carlo (no Box2D):
/// the trap-separated fluid.
///
/// The V traps are those of array_structure.hpp (v_traps) for grains of diameter dg on obstacles of
/// radius R, on the torus Lx x Ly (periodic in x and y, like the fluid). Each pair of trap sites at
/// distance r adds w(r / dg) kT, a step function: w = K_1 for r / dg < r_1, K_2 for r_1 <= r / dg < r_2, ...,
/// 0 beyond the last step; each trap subtracts `reward` kT; each passage a trapped grain closes adds
/// `block` kT; and each obstacle, other than the two holders, whose free gap to a holder is below dg adds
/// `triplet` kT (a third obstacle that makes the trap part of a larger impassable group); and each pair of obstacles with a free gap in [dg, 1.5 dg) adds `narrow` kT (a passage a grain
/// still goes through, barely). A trial move of point i changes only the traps whose two obstacles lie within
/// 2R + dg of its old or new position; those are recomputed exactly, in two small local patterns around
/// the old and the new position, and the rest are kept.

#pragma once

#include <cstddef>
#include <vector>

#include "array_structure.hpp"
#include "matched_fluid.hpp"
#include "obstacles_io.hpp"

namespace hg {

struct PenaltyStep {
    double r = 0.0;  ///< Upper end, in grain diameters dg
    double k = 0.0;  ///< kT per pair of trap sites closer than r (and not closer than the previous step)
};

class TrapPairBias final : public MoveBias {
public:
    /// Steps sorted by r, increasing; the largest r must be below a quarter of each side of the torus.
    /// reward: kT subtracted per trap (a chemical potential of the traps), to hold their number while the
    /// penalty pushes them apart.
    /// block: kT per passage a trapped grain closes, i.e. per obstacle (other than the two that hold it) closer than
    /// R + dg/2 + dg to a trap site: its free gap to a grain resting there is below dg.
    TrapPairBias(const std::vector<Point>& p, double Lx, double Ly, double R, double dg, std::vector<PenaltyStep> steps,
                 double reward = 0.0, double block = 0.0, double triplet = 0.0, double narrow = 0.0);

    [[nodiscard]] double delta(std::size_t i, double x, double y, const std::vector<Point>& p) override;
    void accept() override;

    [[nodiscard]] const std::vector<VTrap>& traps() const { return traps_; }
    [[nodiscard]] double energy() const { return energy_; }
    /// Passages closed by a grain at each kept trap (same order as traps()), and their sum.
    [[nodiscard]] const std::vector<int>& blocks() const { return block_; }
    [[nodiscard]] long total_block() const;
    /// Passages closed by a grain resting at trap t of the pattern p, recounted.
    [[nodiscard]] int block_count(const VTrap& t, const std::vector<Point>& p) const;
    /// Obstacles (other than its two holders) closer than 2R + dg to a holder, at each kept trap, their sum, and the
    /// recount for trap t of the pattern p.
    [[nodiscard]] const std::vector<int>& triplets() const { return tri_; }
    [[nodiscard]] long total_triplet() const;
    [[nodiscard]] int triplet_count(const VTrap& t, const std::vector<Point>& p) const;
    /// Pairs of obstacles with a free gap in [dg, 1.5 dg), kept move by move, and recounted from scratch for p.
    [[nodiscard]] long total_narrow() const { return narrow_; }
    [[nodiscard]] long narrow_count(const std::vector<Point>& p) const;
    /// Energy recomputed from the traps kept (not from scratch: compare traps() with v_traps for that).
    [[nodiscard]] double energy_of_traps() const;
    /// Traps of a pattern on this torus, recomputed from scratch, sites reduced into the box.
    [[nodiscard]] std::vector<VTrap> traps_from_scratch(const std::vector<Point>& p) const;

private:
    [[nodiscard]] double w(double r) const;
    [[nodiscard]] double site_distance(const Point& a, const Point& b) const;
    [[nodiscard]] std::vector<VTrap> local_traps(std::size_t i, double x, double y, const std::vector<Point>& p,
                                                 const std::vector<char>& in_l, double cx, double cy, double ox, double oy,
                                                 bool prefer) const;

    /// Indices of the points within half-width hw of (cx, cy) (minimum image), point i taken at (x, y).
    void near(double cx, double cy, double hw, std::size_t i, double x, double y, const std::vector<Point>& p,
              std::vector<std::size_t>& out) const;
    [[nodiscard]] int cell_of(double x, double y) const;

    [[nodiscard]] int block_count_moved(const VTrap& t, std::size_t i, double x, double y, const std::vector<Point>& p) const;
    [[nodiscard]] int triplet_count_moved(const VTrap& t, std::size_t i, double x, double y, const std::vector<Point>& p) const;
    /// Obstacles other than i with a free gap in [dg, 1.5 dg) to the position (x, y) of point i.
    [[nodiscard]] int narrow_of(std::size_t i, double x, double y, const std::vector<Point>& p) const;

    double Lx_, Ly_, R_, dg_, reward_, block_k_, tri_k_, narrow_k_;
    long narrow_ = 0, pend_dn_ = 0;
    std::vector<int> block_, tri_;
    // Cell list of the points (cells no smaller than the local half-width), updated on accept().
    int ncx_ = 1, ncy_ = 1;
    std::vector<std::vector<std::size_t>> cells_;
    std::vector<int> cell_;
    std::size_t pend_i_ = 0;
    double pend_x_ = 0.0, pend_y_ = 0.0;
    std::vector<PenaltyStep> steps_;
    std::vector<VTrap> traps_;
    double energy_ = 0.0;
    // The move delta() was last asked about.
    std::vector<std::size_t> pend_remove_;  ///< Indices into traps_, descending
    std::vector<VTrap> pend_add_;
    std::vector<int> pend_add_block_, pend_add_tri_;
    std::vector<std::pair<std::size_t, int>> pend_near_;  ///< Kept traps near the move, with their new block count
    std::vector<std::pair<std::size_t, int>> pend_near_tri_;  ///< Kept traps near the move, with their new triplet count
    double pend_de_ = 0.0;
    std::vector<char> in_l_, removed_;  ///< Scratch flags, all zero between calls
};

}  // namespace hg
