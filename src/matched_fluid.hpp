/// \file matched_fluid.hpp
/// \brief Equilibrium fluid whose pair correlation matches a reference pattern at short range
/// (no Box2D): the non-hyperuniform control of the stealthy patterns.
///
/// Points on the torus Lx x Ly interact through a hard core r_core (no overlap: r_core >= 2R) and
/// a tabulated pair potential u(r), in units of kT, given on bins of width dr up to r_cut,
/// interpolated linearly between bin centres and zero beyond. Metropolis Monte Carlo samples the fluid. Iterative Boltzmann inversion
/// (IBI) adjusts u until g(r) matches the reference g(r) on [0, r_cut):
///     u_{n+1}(r) = u_n(r) + alpha ln(g_n(r) / g_ref(r)).
/// The potential vanishes beyond r_cut, so the fluid keeps a finite compressibility and S(k -> 0)
/// > 0, while the reference may have S(k -> 0) = 0: the two differ in the long-range fluctuations
/// and, as far as r_cut, not in the short-range order.

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "array_structure.hpp"
#include "obstacles_io.hpp"
#include "random.hpp"

namespace hg {

struct PairPotential {
    double r_core = 0.0;    ///< Hard core: no two points closer
    double dr = 0.0;        ///< Bin width; bin k covers [k dr, (k + 1) dr)
    std::vector<double> u;  ///< One value per bin, in kT; r_cut = u.size() dr

    [[nodiscard]] double r_cut() const { return dr * static_cast<double>(u.size()); }
    /// u(r) for r >= r_core: linear between bin centres (continuous), 0 from r_cut on.
    [[nodiscard]] double at(double r) const;
};

/// Extra energy of a configuration, beyond the pair potential, that FluidMC::sweep adds to every
/// trial move: delta() returns the change if point i moved to (x, y), given the current points;
/// accept() commits the last move delta() was asked about.
class MoveBias {
public:
    virtual ~MoveBias() = default;
    [[nodiscard]] virtual double delta(std::size_t i, double x, double y, const std::vector<Point>& p) = 0;
    virtual void accept() = 0;
};

/// Metropolis Monte Carlo of n points on the torus with a PairPotential (kT = 1).
class FluidMC {
public:
    /// Starts from random sequential adsorption at the hard core. Throws if the box cannot hold n
    /// points at that core, or if r_cut is not below half of each side.
    FluidMC(double Lx, double Ly, int n, PairPotential pot, std::uint64_t seed);
    /// Starts from the given points (inside [0, Lx) x [0, Ly), none closer than the core).
    FluidMC(double Lx, double Ly, std::vector<Point> start, PairPotential pot, std::uint64_t seed);

    /// Replaces the potential (same core, bins and cut-off).
    void set_potential(const PairPotential& pot);
    /// n sweeps of N single-point trial moves; the step adapts towards 40 % acceptance.
    /// With a bias, its energy change is added to that of the pair potential in every trial move.
    void sweep(int n, MoveBias* bias = nullptr);
    [[nodiscard]] const std::vector<Point>& points() const { return p_; }
    [[nodiscard]] double acceptance() const;
    [[nodiscard]] double step() const { return step_; }
    [[nodiscard]] Box box() const { return Box{Lx_, Ly_, true, true}; }

private:
    void init_cells();
    double energy_of(std::size_t i, double x, double y, bool& overlap) const;
    void cell_insert(std::size_t i);
    void cell_remove(std::size_t i);
    [[nodiscard]] int cell_of(double x, double y) const;

    double Lx_, Ly_;
    PairPotential pot_;
    Rng rng_;
    std::vector<Point> p_;
    int ncx_ = 1, ncy_ = 1;
    std::vector<std::vector<std::size_t>> cells_;
    std::vector<int> cell_;
    double step_;
    long tried_ = 0, accepted_ = 0;
};

struct IbiOptions {
    int iterations = 40;
    int equilibration_sweeps = 200;  ///< Per iteration, before sampling
    int samples = 40;                ///< g(r) samples per iteration
    int sweeps_between = 5;
    int chains = 1;                  ///< Independent chains, run in parallel threads
    double alpha = 0.5;              ///< IBI mixing
    /// Cap of |u| (kT), also the value where the reference has g = 0. It must stay well above the
    /// potential IBI needs at short range: with a cap of 10 kT at rho_O = 0.2 the fitted ramp
    /// reached the cap at r = 0.67 and the small-r tail of g stayed 5-8 times too high.
    double u_max = 40.0;
    /// Starting potential (same bins as g_ref); empty: the potential of mean force -ln g_ref.
    std::vector<double> u_start;
    /// Inverse Monte Carlo (Lyubartsev and Laaksonen 1995) instead of IBI: a Newton step on the
    /// pair counts S_k per bin, whose response to the potential is d<S_j>/du_k = -cov(S_j, S_k),
    /// estimated from the samples of each iteration; the step is alpha times the solution of
    /// (cov + ridge * diag(cov)) du = <S> - S_ref. Converges in a few iterations where IBI
    /// needs hundreds (dense, collectively coupled fluids).
    bool inverse_mc = false;
    double ridge = 0.05;
};

struct IbiStep {
    int iteration = 0;
    double rms = 0.0;      ///< rms of g - g_ref over the bins above the core
    double max_abs = 0.0;  ///< max |g - g_ref| there
    double acceptance = 0.0;
};

struct IbiResult {
    PairPotential pot;
    std::vector<double> g_ref, g;  ///< Per bin, on [0, r_cut)
    std::vector<IbiStep> history;
};

/// Reference g(r) on the torus, averaged over the patterns (equal weight), in bins of dr up to r_cut.
[[nodiscard]] std::vector<double> reference_g(const std::vector<Obstacles>& refs, double dr, double r_cut);

/// Fit of a potential to g_ref (bins of dr from 0), for n points on Lx x Ly with hard core r_core,
/// by IBI or inverse Monte Carlo (IbiOptions::inverse_mc). `log` receives each iteration.
[[nodiscard]] IbiResult fit_potential(double Lx, double Ly, int n, double r_core, double dr,
                                      const std::vector<double>& g_ref, const IbiOptions& opt, std::uint64_t seed,
                                      void (*log)(const IbiStep&) = nullptr);

/// Potential table as text ("# key: value" lines, then "r_lo u" rows, with the reference and the
/// fitted g(r) as two more columns when given), and back (extra columns are ignored).
[[nodiscard]] std::string potential_to_text(const PairPotential& pot, const std::string& header,
                                            const std::vector<double>& g_ref = {}, const std::vector<double>& g = {});
[[nodiscard]] PairPotential potential_from_text(const std::string& text, const std::string& source);

}  // namespace hg
