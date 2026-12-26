# Provenance of the results

What produced the tables of `data/`: which binary ran the simulations, with which seeds, and where this repository stands relative to
that. Every value comes from a table or header of `data/` or from the header of the archived runs (each run's `log.out` records the
git description of its binary, the hash of its parameter file, the Box2D version and its seed). Where a value could not be traced it says
`not recorded`.

## What the hashes mean

The simulations of the paper were run with binaries built from a development repository that is not published. The strings below that
look like `b1-frozen`, `t1-g2-15-g0d761bb` or `372745c` are `git describe` outputs of that repository (a tag, the number of commits
since it and an abbreviated hash; `-dirty` means uncommitted changes in the working tree). **They do not resolve in this repository.**
They are given so that the runs of one stage can be told apart from those of another and so that a reader with access to the
development history can find the commit; they are not a way to check out the code.

This repository was exported from the development repository after the stages were closed. Its `src/` and `tools/` hold one version of
the simulator and the generators; release 1.0.0 is that of the development repository after the last stage, `keppler`, which added the fixed
polygons and capsules of `src/static_shapes.cpp` (without a shapes file the program behaves as before).
The binary built from this repository on the workstation of the paper reproduces digit by digit the archived runs of `keppler` (50 runs)
and of `videos` (six runs, five of them repetitions of runs of `b1`, `ex` and `ex_tri` made on the cluster). For the other stages this has not
been checked. With another processor or compiler a table agrees with the archived one statistically (see `REPRODUCING.md`).

## Common to all stages

| Item | Value |
|---|---|
| Simulator | `hyperGalton2D`, recorded as version 0.1.0 in the archived runs (the version of this release is 1.0.0); Box2D 3.2.0 built with double-precision positions (`BOX2D_DOUBLE_PRECISION`), recorded in every run header as `box2d: 3.2.0 (double)` |
| Contact parameters | `examples/params.in` (restitution 0.5, friction 0.3 at obstacles and walls; time step 0.001, 4 sub-steps, `length_units_per_meter` 0.1); each run's `params.in` and its `params_sha256` are in its directory, not in `data/` |
| Stealthy generator | `hyperuniform2D` 2.2.0 (submodule `external/hyperuniform2D`, tag `v2.2.0`); recorded as `generator_version: 2.2.0` in the arrangement headers |
| Persistent homology | `persistence2D`: 0.4.2 in `t2` and `topology`, 1.1.0 in `ks` and `crossing_field` (submodule `external/persistence2D`, tag `v1.1.0`). Both versions give the same depths for the 125 626 traps of the Lx series |
| Run seeds | `scripts/sweeps/*.toml`: `seed_base = 1` except in R1b (2), AC (501), EX (1001) and EX_TRI (2001); `seeds_per_array` as in each sweep file; the seed of a run is derived from them by `scripts/launch.py` and written in the run's header |
| Arrangement identity | `data/manifests/arrays_sha256.tsv`: `sha256_body` of the 3723 arrangements, whose files are in Zenodo (README, Obstacle arrays); each run header records the `sha256_body` of its obstacle file |
| Per-run provenance in `data/` | not kept: the trajectory files and run logs are not distributed (`data/manifests/README.md` says why there is no table of expected run hashes) |
| Run counts and compute | `data/compute/ledger.tsv` (1236.2 core-hours: 1092.44 of simulation and 143.73 of generation; 10 816 runs) |

## By stage

`Binary of the runs` is the `git:` line of the `log.out` of the archived runs of the stage (the same for all its runs unless noted).
`This repository` is the commit that added the stage's scripts. Arrangement seeds are those written in the generators' scripts (`scripts/<stage>/make_arrays.py` and the
`.in` files of `hyper2D`), listed here as the scripts state them.

| Stage | Binary of the runs (development repository) | Generators of the arrangements (development repository) | Arrangement seeds | This repository |
|---|---|---|---|---|
| `fluid_control` | no runs | `make_fluid` `9765c51-dirty` (the `rho_O = 0.2` potential), `6f33f8b-dirty` (the `rho_O = 0.1` one); `data/fluid_control/*.pot` record the same strings | stealthy 2026 (`hyper2D`), fluids by `make_fluid --seed` | `df11db3` |
| `pilot` | `372745c` | `make_lattice` 0.1.0, `make_fluid` `6f33f8b-dirty`, `hyper2D` 2.2.0 | perturbed lattices and fluids `1..30` (`--seed-base`), stealthy by the `.in` file | `e7adf27` |
| `lx_series` | `372745c` | `make_fluid` `bb42871-dirty` (300 files) and `6f33f8b-dirty` (100), `hyper2D` 2.2.0 | stealthy `20000..`, `40000..`, `80000..`, `160000..` by width | `e7adf27` |
| `topology` | no runs (analyses the Lx-series arrangements) | as `lx_series` | not applicable | `e7adf27` |
| `t1` | `372745c` | `make_lattice` 0.1.0, `make_fluid` `6f33f8b-dirty`, `hyper2D` 2.2.0 | stealthy `hyper2D` bases 110000 (chi 0.1), 130000 (chi 0.3), 145000 (chi 0.45), +1000000 at `rho_O = 0.1`; perturbed lattices 1..30 (pilot, `perturbed-matchv`), 1001.. (`matchw`), 3001.. (`matchs`); fluids and RSA 1..30; calibration lattices from 900001 | `6b0279c` |
| `t2` | `t1-g2-15-g0d761bb` | arrangements of `lx_series` and `t1` | as those stages | `6b0279c` (producers updated in `f1fb85b`) |
| `s1` | `t1-g2-15-g0d761bb` | `make_lattice` 0.1.0 and the T1 arrangements | lattices have no seed; the runs differ in the run seed | `6b0279c` |
| `x1` | no runs (the trajectories of `t1` and `pilot`) | as those stages | not applicable | `6b0279c` |
| `b1` | `b1-frozen` | `make_lattice` 0.1.0 (the triangular lattice, the perturbed lattices), the T1 stealthy and fluid arrangements (rescaled by 1/d') | as `t1` | `3ef5e7a` |
| `b1c` | `b1c-frozen` | none of its own: the T1 stealthy and fluid arrangements arr012-arr028 without arr017, rescaled by 1/d' | as `t1` | `3ef5e7a` |
| `t3` | `t3-frozen` | `separate_traps` `b1c-frozen-4-gc36fd5b-dirty` | seed = arrangement index (`t3/make_arrays.py`) | `3ef5e7a` |
| `t4` | `t4-frozen` | `scripts/t4/long_range.py` (version 1) on the `b1c` stealthy arrangements | as `t1` | `3ef5e7a` |
| `t5` | `t5-frozen` | `separate_traps` `t4-frozen-7-g5622566-dirty` | seed = arrangement index | `3ef5e7a` |
| `t6` | `t6-frozen` | `separate_traps` `x2-frozen-11-gcaa4d87-dirty` | seed = arrangement index | `3ef5e7a` |
| `t7` | `t7-frozen` | `separate_traps` `t6-frozen-8-gea2673f`, `make_fluid`, `hyper2D` 2.2.0 | stealthy 3030-3077; fluid seed = index + 1; `separate_traps` seed = index | `3ef5e7a` |
| `t8` | `t7-frozen-6-gc9113fe` | `separate_traps` `t7-frozen-3-gba9cb64-dirty` (new arrangements) and `t6-frozen-8-gea2673f` (those of T7), `hyper2D` 2.2.0 | stealthy 3000 + index; as `t7` | `3ef5e7a` |
| `local`, `hp2`, `hp3`, `dense_flow` | no runs (analyse those of `b1`, `b1c`, `t3`-`t8`) | as those stages | not applicable | `6983ee5` (`local`, `hp2`, `hp3`), `79ae2f5` (`dense_flow`) |
| `r1` | `b5-frozen` (the three sweeps) | the arrangements of `pilot` and `t7` | as those stages; R1b uses a second injection sequence (`seed_base = 2`) | `6983ee5` |
| `g1_bruno2003` | `data/g1_bruno2003/*`: `6eda4e9` and `1f0e370` (Box2D tables), `a52fb8a` (plate drag), `0922b2a` (the event-driven model, `event_galton`) | none (the geometries are generated by the script) | 1729, 2000 grains per run | `9847fa4` |
| `calibration` | not recorded | none | not recorded | `608f280` |
| `ac` | `a2-frozen-35-g2553509` | arrangements of `t1` | as `t1` | release 1.0.0 |
| `ex`, `crossing_field` | `a2-frozen-35-g2553509` | arrangements of `t1` and `b1` | as those stages | release 1.0.0 |
| `videos` | development version of 5 to 25 December 2026 | arrangements of `t1` and `b1` | as those stages; five of the six runs repeat runs of `b1`, `ex` and `ex_tri` with frames | release 1.0.0 |
| `ks` | no runs (analyses those of `s1` and `t2` and the arrangements of `fluid_control`, `t1` and `lx_series`) | as those stages | not applicable | release 1.0.0 |
| `keppler` | see `data/keppler/README.md` | none (the geometry is written by `scripts/keppler/make_inputs.py`) | 10001-10010, 20101-20120, 20201-20210, 20301-20310 | release 1.0.0 |
| Fig. 1 sketch | `b5-frozen-17-g14727a0` (`data/figure1/sketch_run.txt`, `params_sha256: 6ab9d0e0d5f0200d3b89920ad2a06ec3b2463d168ffb6078d1ae2c0191dc9c7b`) | `data/figure1/*.obs` (the fluid one: `make_fluid` `6f33f8b-dirty`) | as `t1` | `6df1c77` |

`params_sha256` appears in `data/` only for the Fig. 1 sketch; every archived run header carries its own. The `.pot` files of
`data/fluid_control` record the git state of `make_fluid` that fitted them (`-dirty` in both: the fit was run from a working tree with
changes that are not in the history).

The 3723 arrangements are listed with their `sha256_body` in `data/manifests/arrays_sha256.tsv`. `check_all.sh` regenerates some of them
(stealthy with `hyper2D`, RSA, lattices, the stealthy patterns of three stages) and compares them with the manifest; the matched fluids and the
`separate_traps` arrangements are not checked at that level because their last digits depend on the C library (see Limits).

## Limits

- **Cross-machine determinism.** The same binary and seed give the same trajectories on one machine (tests `simulation`, `board`, `dense`).
  Another CPU, compiler or C library can change the last bits of a floating-point operation, and the dynamics of a granular flow
  through obstacles is chaotic: a different but equally valid trajectory follows. Tables computed from re-simulated runs therefore
  agree with those of `data/` statistically. Several generators (`make_fluid`, `separate_traps`) use `exp` and `log` of the C library and
  are not guaranteed bit-identical across systems either; the arrangements are checked against the manifest and a difference is
  reported, not assumed away. The stealthy patterns (`hyper2D`) are bit-identical when they are generated again on the
  workstation of the paper (AMD Ryzen 5 5600X, GCC 16). On an Intel Xeon the minimisation ended in a different minimum, also stealthy and with the same
  first-neighbour distance.
- **Provisional tolerances.** The tolerances of the `stat` comparisons in `scripts/reproduce/compare_spec.tsv` were set before any
  replicate was run and are not calibrated against a second run on another machine.
- **Development hashes.** The git descriptions above are those of an unpublished repository. A stage's binary was built from the
  development tree at that point, including uncommitted changes where marked `-dirty`.
- **GUDHI.** `scripts/topology/` and `scripts/hp2/level2.py` use the Python module `gudhi`, which is not packaged in Debian; the
  persistent-homology tables of the paper come from `persistence2D` (built against the GUDHI headers) and the cross-check against the
  module is an optional step that is skipped when the module is missing.
- **Data of other authors.** The points read from the figures of Bruno et al. (2003) and Table 1 of Keppler et al. (2026) are not distributed. The
  transient tables of `g1_bruno2003` and Fig. S1 need the first, and the comparison of `keppler` the second (`README.md` in their directories of `data/`).
- **Not reproduced by the chain.** The two matched-fluid potentials (`data/fluid_control/*.pot`; `FIT=1` refits them in about 70 min on
  12 threads, giving a potential that need not be identical), `data/calibration/precision_check.txt` (needs a second Box2D build in single
  precision), `data/r1/smoke.txt` (hardware timings), `data/t8/imc_residual.txt` (about 6 core-hours of refits) and the two plate-drag
  tables of G1 (an irregular set of 44 runs).
