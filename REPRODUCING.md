# Reproducing the paper

Three levels, from cheap to complete. Each one says what it shows and what it does not.

| Level | What | Time | Command |
|---|---|---|---|
| A | The figures of the paper and of its Supplementary Information, drawn from the tables of `data/` | seconds | `python3 scripts/figures/figures.py` |
| B | A reduced check of the whole chain: small runs of the simulator, a few regenerated arrangements, the tables that follow from other tables | about 5 min (`--quick`: 2 min) | `scripts/reproduce/check_all.sh` |
| C | The full reproduction, stage by stage: arrangements, sweeps, collection, analysis, comparison with `data/` | 1236 core-hours | `scripts/reproduce/run_stage.sh STAGE` |

Everything below assumes the build of the README (`cmake -S . -B build && cmake --build build -j`, executables in `bin/`) and
`scripts/setup_external.sh` (the arrangement generator `hyper2D`; `persistence2D` only for the stages `topology`, `t2`, `ks` and `crossing_field`).
Nothing here writes into `data/`: the chain works in `runs/reproduce/data`, a copy of it.

## Level A: figures

    python3 scripts/figures/figures.py            # all figures into figures/
    python3 scripts/figures/figures.py 3 S5       # some of them

Needs numpy, scipy and matplotlib. It proves that the figures follow from the tables, not that the tables follow from the simulator.

## Level B: reduced check

    scripts/reproduce/check_all.sh [--quick] [--keep] [--dir DIR]

Steps, each reported as `ok` or `FAILED`; exit status 1 if one fails; nothing is written under `data/`.

| Step | What it checks |
|---|---|
| build | executables present; Box2D 3.2.0 with double-precision positions |
| externals | `hyper2D` built (it is built if missing) |
| spec | every table of `data/` has a comparison rule (`compare_data.py --check-spec`) |
| arrays | the arr000 of Fig. 1 regenerated (stealthy with `hyper2D`, RSA, triangular and perturbed lattice) plus the stealthy patterns of the pilot, the Lx series and the matched-fluid control, against `data/manifests/arrays_sha256.tsv`: bit for bit for RSA and the lattices; a stealthy pattern that differs (other processor) must be stealthy and have the first-neighbour distance of the ensemble |
| tables | local development and validation, class means of the dense flow, recomputed from tables and compared |
| figures | level A, into the work directory: the 17 figures |
| submit | `launch.py ... submit --dry-run` writes the SLURM batches of a small sweep, nothing is submitted |
| dilute | one arrangement per family (rho_O = 0.2), 200 grains each, run and analysed with `launch.py`; the trapped fraction, D_eff, v_y and l_x are compared with the family means of `data/t1/families.dat` within 4 standard errors (`check_runs.py dilute`) |
| dense | one stealthy and one matched-fluid arrangement at d' = 1.2, feed rate 0.03, 2500 grains; pile share and T_inf against the class means of `data/dense_flow/classes.dat` (`check_runs.py dense`); skipped with `--quick` |

The runs are single trajectories of a chaotic system and one arrangement is not a class. The `dilute` and `dense` steps are a screen for
gross errors (a wrong contact model, a mis-scaled arrangement, a broken analysis), not a test of equivalence. The `ctest` test
`reproduce_quick` runs `check_all.sh --quick` (label `reproduce`); `cmake -DHG_REPRODUCE_FULL=ON` also registers the full run
(label `reproduce-full`). Both are skipped, not failed, when `hyper2D` is not built.

## Level C: full reproduction

    scripts/reproduce/run_stage.sh list                  # stages, in dependency order
    scripts/reproduce/run_stage.sh [-n] [-c] [-s] [-j N] STAGE [STEP ...]

Stages, in the order to run them: `fluid_control pilot lx_series topology t1 t2 ac s1 x1 b1 b1c t3 t4 t5 t6 t7 t8 local hp2 hp3
dense_flow r1 ex crossing_field videos ks g1_bruno2003 keppler calibration`. `STAGE` may also be `all`. A stage uses the arrangements and runs of the stages it
needs (the line `NEEDS` of `run_stage.sh list` output and the table below), so run them in this order, in the same `HG_RUNS`.

Steps (default: `all`): `arrays` (generate the arrangements and verify them against the manifest), `sweep` (run the sweeps of the
stage), `collect`, `analyse` (tables into `$HG_REPRO/data`), `compare` (`compare_data.py` against `data/`), `calib` (optional
calibrations of the generators, hours), `status`, `cost`, `unpack ARCHIVE...` (unpack a `SWEEP-results-DATE.tar.xz` written by `launch.py pack`).

Options: `-n` prints the commands and runs nothing; `-j N` sets the processes (default all cores); `-c` submits the sweeps to SLURM
instead of running them (`launch.py ... submit`; it stops after submitting, and `collect analyse compare` are run when the jobs are
done); `-s` with `-c` only writes the batches (`submit --dry-run`).

Environment (see `scripts/reproduce/common.sh`): `HG_RUNS` (arrangements and sweep outputs; default `runs/`), `HG_REPRO` (work area;
default `$HG_RUNS/reproduce`), `HG_BIN`, `HG_BIN_STATIC` (the executables the sweeps run; the static binaries of `bin-static/`
on a cluster, else `HG_BIN`), `HYPER2D`, `P2D`, `JOBS`.

### Cost

Core-hours are single-thread CPU time from `data/compute/ledger.tsv` (`python3 scripts/reproduce/stage_costs.py`). On N cores the wall
time is about core-hours / N, plus the queue on a cluster. Stages not listed run no simulation.

| stage | runs | trajectories | simulation core-h | generation core-h | total core-h |
|---|---:|---:|---:|---:|---:|
| fluid_control | 0 | 0 | 0.00 | 15.00 | 15.00 |
| pilot | 360 | 360000 | 21.20 | 10.31 | 31.51 |
| lx_series | 3000 | 3000000 | 310.18 | 17.23 | 327.41 |
| t1 | 720 | 720000 | 59.66 | 0.54 | 60.20 |
| t2 | 800 | 800000 | 104.13 | 0.00 | 104.13 |
| ac | 420 | 420000 | 35.04 | 0.00 | 35.04 |
| s1 | 1700 | 850000 | 20.44 | 0.00 | 20.44 |
| b1 | 858 | 1910641 | 315.20 | 0.00 | 315.20 |
| b1c | 96 | 240000 | 4.16 | 0.00 | 4.16 |
| t3 | 97 | 242500 | 8.15 | 3.80 | 11.95 |
| t4 | 144 | 360000 | 11.56 | 0.05 | 11.61 |
| t5 | 96 | 240000 | 7.95 | 5.20 | 13.15 |
| t6 | 96 | 240000 | 7.91 | 14.60 | 22.51 |
| t7 | 288 | 720000 | 23.92 | 13.40 | 37.32 |
| t8 | 384 | 960000 | 31.58 | 63.60 | 95.18 |
| r1 | 960 | 1680000 | 90.66 | 0.00 | 90.66 |
| ex | 360 | 720000 | 22.25 | 0.00 | 22.25 |
| crossing_field | 100 | 200000 | 4.27 | 0.00 | 4.27 |
| g1_bruno2003 | 284 | 568000 | 12.97 | 0.00 | 12.97 |
| keppler | 53 | 53000 | 1.21 | 0.00 | 1.21 |
| total | 10816 | 14284141 | 1092.44 | 143.73 | 1236.17 |

The ledger rows of B1 include the exploratory clogging pilot (38 runs, 13.8 core-h) and four repeated runs with frames (0.8 core-h) that
are not in the chain; the chain's two B1 sweeps are 816 runs, 300.6 core-h. The T3 row includes one repeated run (bit-identity check).
The stages `topology`, `x1`, `local`, `hp2`, `hp3`, `dense_flow` and `ks` analyse stored runs; the time of the analyses is not in the ledger
(minutes to an hour on a workstation). The total of the last table of the Supplementary Information, 10 815 runs, leaves out that repeated run.
The sweep `ex_tri_hpt` of `crossing_field` (20 runs, 0.6 core-h) and the six runs of `videos` (0.3 core-h) are not in the ledger.

### How a table is compared

`scripts/reproduce/compare_data.py --stage STAGE` compares each table the chain wrote with the table of `data/`; the rule of each
table is in `scripts/reproduce/compare_spec.tsv` (`compare_data.py --list` prints it), and the comparison says which rule it applied.
Lines starting with `#` (headers with paths, hashes and dates) are not compared; tokens are split on white space, `|`, `[` and `]`.

| Mode | For | Test |
|---|---|---|
| `numeric` | tables that are deterministic given their inputs: arrangement statistics, tables derived from other tables | every number within `rtol` 1e-6, every other token equal. A difference is an error somewhere in the chain or the environment (numpy and scipy versions can move the last printed digit) |
| `exact` | counts and hashes | text equal |
| `stat` | tables computed from re-simulated trajectories | each number within `rtol` and `atol` of its spec row; the table is `CONSISTENT` if at least 90 % of the numbers are within and every other token and the shape agree. Outliers are listed |
| `manual` | not produced by the chain (a long optional fit, third-party data, hardware timings) | `SKIP`, with the reason |

A row whose note starts with `optional` is compared if the chain produced the table and `SKIP`ped otherwise (it needs a package that is
not installed or data that is not distributed). A token that is `nan` in the expected table and a number in the regenerated one is
counted apart and reported.

Why `stat` and not exact. The same binary and seed give the same trajectories (tests `simulation`, `board`, `dense`). Another compiler, libm or
CPU gives other trajectories, because the dynamics is chaotic, and equally valid ones. The tables that come from simulation therefore agree
statistically. The tolerances of `stat` rows (`rtol` 0.2, `atol` 0.01, fraction 0.9) are provisional: they were set before any
replicate was run and are not calibrated, so a `DIFF` on a `stat` table is a reason to look, not yet proof of an error. With the
archived runs, or with the same binary and flags that made them, `BIT_IDENTICAL=1 scripts/reproduce/run_stage.sh STAGE compare` (or
`compare_data.py --bit-identical`) compares the `stat` tables as `numeric` with `rtol` 1e-9. The analysis steps of T1, B1C, T3 to T7 and
of the `local`, `hp3` and `dense_flow` stages were run on the archived runs in this way and agree with `data/`.

### The stages

`needs` are earlier stages whose arrangements or runs the stage reads. Where the generation of arrangements is deterministic, the
arrangements are verified against `data/manifests/arrays_sha256.tsv` by `arrays`. On the workstation of the paper (AMD Ryzen 5 5600X,
GCC 16) they are bit-identical. On another processor, the minimisation of the stealthy patterns and the Monte Carlo of the fluids can end in
other digits, and so in another realisation of the same ensemble: this is reported, the chain goes on, and `compare` treats every table as `stat`
(`BIT_IDENTICAL=1` makes it stop instead).

To start from the same arrangements instead of generating them, unpack the archive deposited in Zenodo in `$HG_RUNS` (README, Obstacle
arrays) and run the stage without its first step: `run_stage.sh STAGE sweep collect analyse compare`.

| Stage | What it reproduces | needs | Tables |
|---|---|---|---|
| `fluid_control` | 8 stealthy patterns, the fitted potential (`FIT=1` refits it, 70 min on 12 threads; default: the shipped `.pot`), 12 matched fluids | none | `data/fluid_control` |
| `pilot` | 30 stealthy, perturbed-lattice and matched-fluid arrangements at rho_O = 0.2 and 0.1, 360 runs | `fluid_control` | `data/pilot` has none; its runs feed T1 and X1 |
| `lx_series` | 100 stealthy and 100 fluid at four widths; variance between arrangements, trap capture; 3000 runs | `fluid_control` | `data/lx_series` |
| `topology` | persistent homology of the Lx-series arrangements (`persistence2D`); the check against GUDHI only if the Python module `gudhi` is installed | `lx_series` | `data/topology` |
| `t1` | nine families at two densities, 720 runs | `pilot` | `data/t1` |
| `t2` | capture per trap against trap depth and arrival energy, 800 runs | `lx_series`, `t1` | `data/t2` |
| `ac` | correlation between lateral steps of single grains, 420 runs with the trajectories sampled every 0.25 d and the collisions recorded | `t1` | `data/ac` |
| `s1` | separation of grain sizes, 1700 runs and two short side runs | `t1` | `data/s1` |
| `x1` | mixing of two sources by superposition of dilute propagators (no new runs; needs the trajectories of `t1` and `pilot`) | `t1`, `pilot` | `data/x1` |
| `b1` | dense survey, four sizes and four feed rates, and the dilute reference, 816 runs | `t1` | `data/b1` |
| `b1c` | confirmation, 16 new stealthy and 16 fluid arrangements, 96 runs | `t1`, `b1` | `data/b1c` |
| `t3` to `t6` | fluid with the V traps, the block or the triplets moved; stealthy with long-range noise (T4) | `t1`, `b1c` (`t5` for `t6`) | `data/t3` ... `data/t6` |
| `t7`, `t8` | the piling gap between stealthy and the low-triplet fluid; the narrow pairs and the g(r) of the matched fluid | `fluid_control`, `pilot`, `t6`; `t7` for `t8` | `data/t7`, `data/t8` |
| `local`, `hp2`, `hp3` | local descriptors of the arrangements and what sets the piles; the persistent homology of the free gaps (`hp2` needs the Python module `gudhi`); the free space of the bare arrangement | `b1`, `b1c`, `t3`-`t6` | `data/local`, `data/hp2`, `data/hp3` |
| `dense_flow` | every arrangement run at d' = 1.2 with its descriptors and outcomes; class means | `b1c`, `t3`-`t8`, `hp3` | `data/dense_flow` |
| `r1` | robustness to the contact model (dilute, dense and a second injection sequence), 960 runs | `pilot`, `t7` | `data/r1` |
| `ex` | exit distributions of the dense flow from a central source: stealthy, matched fluid (300 runs) and triangular lattice (60 runs) | `t1`, `b1` | `data/ex` |
| `crossing_field` | the `ex` runs at the highest feed rate with the trajectories sampled every 0.25 d (120 runs); field of crossings and its persistent maxima (`persistence2D`) | `t1`, `b1` | `data/crossing_field` |
| `videos` | six runs with frames; the final state of Fig. 6 and, with `ffmpeg`, Online Resources 1 and 2 | `t1`, `b1` | `data/videos` |
| `ks` | whole distributions, stealthy against matched fluid: g(r), first neighbours, trap depth, exits and arrival at traps (no new runs; `persistence2D`) | `fluid_control`, `t1`, `lx_series`, `s1`, `t2` | `data/ks` |
| `g1_bruno2003` | the single-particle test against Bruno et al. (2003): 8 Box2D contact pairs, the collision record and the event-driven model; the transient tables need the digitised Fig. 4 of Bruno et al., which is not distributed | none | `data/g1_bruno2003` |
| `keppler` | exit distribution in the board of Keppler et al. (2026): 10 repetitions of the base configuration and of four variants, run by `scripts/keppler/run.sh`; the comparison needs Table 1 of that paper, which is not distributed | none | `data/keppler` |
| `calibration` | effective restitution; the single-against-double-precision check needs a second Box2D build and is not run by the chain | none | `data/calibration` |

`run_stage.sh STAGE` prints the commands it runs (the same as `-n`, without running), so that each stage can be run by hand.

### Notes

- The sweep definitions are in `scripts/sweeps/*.toml`. The generators of `t1`, `s1`, `b1`, `b1c`, `t3` to `t8` also write them;
  `arrays` prints a note if the regenerated sweep differs from the tracked one.
- Results of an earlier run can be put in place with `run_stage.sh STAGE unpack SWEEP-results-DATE.tar.xz` (the archive written by
  `launch.py pack`; it unpacks into `$HG_RUNS/SWEEP_results` and links `$HG_RUNS/SWEEP`), then `STAGE collect analyse compare` run on
  them without simulating.
- Cluster: build the static binaries (README), `run_stage.sh -c STAGE`, wait for the jobs, `run_stage.sh STAGE collect analyse compare`.
  `scripts/bundle.py SWEEP.toml DIR` makes a self-contained bundle of a sweep to copy to the cluster.
- The two `.pot` potentials of `fluid_control`, `calibration/precision_check.txt`, `r1/smoke.txt` and `t8/imc_residual.txt` are `manual`:
  the chain does not produce them (`PROVENANCE.md` and the notes of the stages say how they were made).
