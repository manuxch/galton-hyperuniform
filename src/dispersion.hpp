/// \file dispersion.hpp
/// \brief Dilute-mode observables from trajectory files, with a nested bootstrap (no Box2D).
///
/// The ensemble is two-level: M arrangements (obstacle files, identified by sha256_body) times n_m
/// trajectories each. Every arrangement has the same weight in the pooled estimates, whatever its
/// n_m. For each observable o the output gives:
///  - the pooled estimate and a percentile confidence interval from a nested bootstrap (resample
///    arrangements, then trajectories inside each drawn arrangement; never a flat bootstrap);
///  - the decomposition Var(o_hat) = var_between / M + var_within / (M n): var_between is the
///    variance of the per-arrangement values o_m minus their sampling noise, var_within the
///    per-trajectory variance (n_m times the bootstrap variance of o_m), averaged over arrangements.
///
/// Observables, for each sample depth and for the exit (y = 0): fraction of grains that reached it,
/// mean, variance and non-Gaussian parameter alpha2 = <dx^4>_c / (3 <dx^2>_c^2) - 1 (central
/// moments; the excess kurtosis is 3 alpha2) of the lateral displacement dx, and (sample depths
/// only) the mean time t_mean at which the grains that got there reached it; between consecutive
/// depths, the drift velocity v_y = (y2 - y1) / (t_mean(y2) - t_mean(y1)); global: trapped
/// fraction, mean and variance of the exit time of the grains that left, and three fits over the
/// sample depths y >= fit_min_depth (so that the transient near the top of the band can be left
/// out): var(y) = 2 D_eff y^beta (least squares in log-log); the linear var(y) = var_dx_0 + l_x y,
/// whose slope is the transverse dispersivity l_x = 2 D_x / <v_y> of Bruno et al. (2003); and the
/// linear t_mean(y) = t_0 + y / v_y_fit, the mean drift velocity as they define it (slope of y
/// against <t>). D_x = l_x v_y_fit / 2.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "trajectory_io.hpp"

namespace hg {

/// The trajectories of one arrangement, possibly gathered from several files (seeds).
struct Arrangement {
    std::string sha256_body;
    std::vector<std::string> files;
    std::vector<double> depths;
    bool has_times = false;  ///< The input files had the time at each depth
    /// values[c][i]: column c of trajectory i. Columns: dx at each depth (NaN if not reached), the
    /// displacement at exit (NaN if trapped), the exit time (NaN if trapped), then the time at each
    /// depth (NaN if not reached, or if the files had no times).
    std::vector<std::vector<double>> values;
    std::vector<char> trapped;
    [[nodiscard]] std::size_t size() const { return trapped.size(); }
};

/// Groups files by obstacle_sha256_body. All files must have the same sample depths, and all or
/// none must have the times at depth; the same (sha256_body, seed) twice is an error (the same data
/// counted twice).
[[nodiscard]] std::vector<Arrangement> group_arrangements(const std::vector<TrajectoryFile>& files);

/// Name and depth label ("2", "exit" or "-") of each observable, in output order.
struct ObservableId {
    std::string name;
    std::string where;
};
[[nodiscard]] std::vector<ObservableId> observable_ids(const std::vector<double>& depths);

/// The observables of a list of arrangements, each given as a list of trajectory indices (a
/// bootstrap draw, or every trajectory). Same order as observable_ids. NaN where undefined.
[[nodiscard]] std::vector<double> observables(const std::vector<const Arrangement*>& arr,
                                              const std::vector<std::vector<std::uint32_t>>& idx,
                                              double fit_min_depth = 0.0);

/// Least-squares fit of log v = log(2 D) + beta log y. Returns {D, beta}; NaN if fewer than two
/// usable points (finite, positive).
struct PowerFit {
    double D;
    double beta;
};
[[nodiscard]] PowerFit fit_power(const std::vector<double>& y, const std::vector<double>& v);

/// Ordinary least squares y = intercept + slope x. NaN if fewer than two usable (finite) points.
struct LineFit {
    double intercept;
    double slope;
};
[[nodiscard]] LineFit fit_line(const std::vector<double>& x, const std::vector<double>& y);

struct StatsOptions {
    int bootstrap = 1000;      ///< Replicates of the nested bootstrap
    int inner = 200;           ///< Replicates of the per-arrangement bootstrap (within variance)
    double confidence = 0.95;
    std::uint64_t seed = 1;
    double fit_min_depth = 0.0;  ///< Smallest sample depth used in the fits
};

struct ObservableResult {
    ObservableId id;
    double estimate;
    double ci_lo, ci_hi;   ///< Percentile interval of the nested bootstrap
    double se;             ///< Standard deviation of the nested bootstrap replicates
    double var_between;    ///< Between-arrangement variance (NaN if M < 2)
    double var_within;     ///< Per-trajectory within-arrangement variance
    double between_share;  ///< (var_between / M) / (var_between / M + var_within / (M n)), NaN if M < 2
};

/// One arrangement's values: the input of comparisons between classes (scripts/compare_classes.py).
struct ArrangementResult {
    std::string sha256_body;
    std::size_t n = 0;                  ///< Trajectories
    std::vector<double> value;          ///< Each observable, from all its trajectories (observable_ids order)
    std::vector<double> sampling_var;   ///< Variance of value over the inner bootstrap
};

struct StatsResult {
    std::size_t M = 0;          ///< Arrangements
    double n_mean = 0.0;        ///< Mean trajectories per arrangement
    std::size_t n_total = 0;
    std::vector<ObservableResult> obs;
    std::vector<ArrangementResult> per_arrangement;  ///< Input order of the arrangements
};

[[nodiscard]] StatsResult analyze(const std::vector<Arrangement>& arr, const StatsOptions& opt);

}  // namespace hg
