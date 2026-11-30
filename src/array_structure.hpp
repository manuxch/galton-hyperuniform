/// \file array_structure.hpp
/// \brief Structural statistics of an obstacle pattern (no Box2D), for tools/array_stats.
///
/// Two kinds of quantities:
///
/// - **Predictors of the dynamics**: nearest-neighbour distances, the free gaps between close
///   pairs, V traps (pairs a grain cannot pass and on which it can rest) and the void (hole)
///   distribution. They always use the geometry the grains see: periodic in x, open in y.
/// - **Spectral and correlation statistics**: S(k), the number variance and g(r). They take a box
///   that may also be periodic in y, to compare with generators that work on the torus
///   (hyperuniform2D).
///
/// Lengths in grain diameters (d = 1). Distances across a periodic edge use the minimum image,
/// which needs every search radius below half the period.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "obstacles_io.hpp"

namespace hg {

/// Box of a pattern: [0, Lx) x [0, Ly), periodic in the directions flagged.
struct Box {
    double Lx = 0.0;
    double Ly = 0.0;
    bool periodic_x = true;
    bool periodic_y = false;
};

/// The box the grains see (periodic in x for periodic_x files, never in y).
[[nodiscard]] Box dynamic_box(const Obstacles& o);

/// Distance from each point to its nearest neighbour (+inf if it has none).
[[nodiscard]] std::vector<double> nearest_distances(const std::vector<Point>& p, const Box& b);

struct ClosePair {
    std::size_t i = 0, j = 0;  ///< i < j
    double distance = 0.0;     ///< Centre to centre
    double dx = 0.0, dy = 0.0; ///< Minimum-image vector from i to j
};

/// Pairs closer than r_max, each once.
[[nodiscard]] std::vector<ClosePair> close_pairs(const std::vector<Point>& p, const Box& b, double r_max);

struct VTrap {
    std::size_t i = 0, j = 0;
    Point grain;  ///< Centre of the resting grain, x reduced to [0, Lx) when periodic
};

/// V traps for a grain of diameter dg on obstacles of radius R, under gravity along -y. A pair is a
/// trap when (1) its free gap, distance - 2R, is below dg, so the grain cannot pass between them;
/// (2) at the upper point at distance R + dg/2 from both centres the grain lies strictly between
/// them in x, so the two contact normals bracket the vertical and it rests without friction; and
/// (3) no other obstacle overlaps the grain there. Traps that need friction, or a third obstacle,
/// are not counted.
[[nodiscard]] std::vector<VTrap> v_traps(const std::vector<Point>& p, const Box& b, double R, double dg);

/// Distance from n uniform random points to the nearest point of the pattern (the void, or hole,
/// nearest-neighbour distribution), sorted ascending. The points keep `margin` away from every edge
/// that is not periodic: beyond the last row of an open band lies empty space, not a void.
[[nodiscard]] std::vector<double> void_distances(const std::vector<Point>& p, const Box& b, int n,
                                                 std::uint64_t seed, double margin);

struct WindowCount {
    double radius = 0.0;
    double mean = 0.0;
    double variance = 0.0;  ///< Unbiased, over the windows
    int windows = 0;
};

/// Number variance by direct count in circular windows: `windows` centres per radius, uniform in
/// the box and a radius away from every edge that is not periodic. Radii without room are skipped.
[[nodiscard]] std::vector<WindowCount> number_variance(const std::vector<Point>& p, const Box& b,
                                                       const std::vector<double>& radii, int windows,
                                                       std::uint64_t seed);

struct GrBin {
    double r = 0.0;  ///< Bin centre
    double g = 0.0;
    long pairs = 0;  ///< Ordered pairs counted in the bin
};

/// Pair correlation in bins of width dr up to r_max. Reference points are those at least r_max from
/// every edge that is not periodic (minus sampling); their neighbours are all points.
[[nodiscard]] std::vector<GrBin> pair_correlation(const std::vector<Point>& p, const Box& b, double r_max,
                                                  double dr);

struct Mode {
    double kx = 0.0, ky = 0.0;
    double S = 0.0;
};

/// S(k) = |sum_j exp(-i k.r_j)|^2 / N on k = 2 pi (nx/Lx, ny/Ly), 0 < |k| <= k_max, on the half
/// plane nx > 0 or (nx = 0, ny > 0), as hyperuniform2D. Exact for a pattern periodic in both
/// directions; otherwise the same sums on the same grid.
[[nodiscard]] std::vector<Mode> structure_factor(const std::vector<Point>& p, const Box& b, double k_max);

}  // namespace hg
