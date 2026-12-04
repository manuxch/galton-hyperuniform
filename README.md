# galton-hyperuniform

Code to regenerate the numbers and figures of the paper *Does hyperuniformity matter for a
granular Galton board?* (Physical Review E). It contains the simulator `hyperGalton2D` (finite-size
disks falling under gravity through a periodic-x channel of circular obstacles, Box2D 3.2 contacts),
the tools that generate and analyse obstacle arrangements (stealthy hyperuniform, matched fluid,
perturbed and perfect lattices, RSA), and the tests of both.

The repository holds the build system, the simulator, the tools and their tests, the scripts of every
stage of the study (arrangement generation, sweep definitions, analyses), the tables they produce and
the figure scripts. The reproduction guide is added in a later commit.

## Requirements

Debian testing packages:

    sudo apt install g++ cmake git python3-numpy python3-scipy python3-matplotlib libboost-dev

(C++20 compiler, CMake >= 3.21, Python >= 3.11.) Not packaged in Debian, and not installed by
anything in this repository:

- **Box2D 3.2.0**, built with double-precision positions. CMake fetches the official tag `v3.2.0`
  from <https://github.com/erincatto/box2d> and builds it inside the build tree, so the first
  configure needs network access. To build offline, give CMake a checkout of that tag with
  `-DFETCHCONTENT_SOURCE_DIR_BOX2D=/path/to/box2d`, or a tree you built yourself with
  `-DBOX2D_ROOT=/path/to/box2d` (its double-precision build tree is expected in
  `${BOX2D_ROOT}/build-double`, or give `-DBOX2D_BUILD_DIR`). The configuration refuses a
  single-precision Box2D build.
- **GUDHI** headers (>= 3.10), needed only to build `persistence2D` (trap-depth analysis, stage T2 of the sweeps); `libboost-dev`
  provides the Boost headers it also needs. The Python module `gudhi` 3.13.0 (from pip) is needed
  only for the T2 cross-check and for the `cells` descriptor of the HP2 analysis.

## Get the code

    git clone --recurse-submodules <repository URL>
    cd galton-hyperuniform

(or `git submodule update --init` in an existing clone). The submodules in `external/` are the
generators written by the same author and pinned to the versions used for the paper:
`hyperuniform2D` (tag `v2.2.0`, MIT licence) and `persistence2D` (tag `v0.4.2`, the same commit 735964f as release 1.0.0, archived at Zenodo as doi:10.5281/zenodo.24804299; `height_exact` entered in 0.2.0, commit `40a973b`, and gives identical bars in v0.4.2; the earlier `dc74dfd` has no `height_exact` filtration).

## Build and test

    cmake -S . -B build
    cmake --build build -j
    ctest --test-dir build

The executables (`hyperGalton2D`, `galton_stats`, `array_stats`, `make_fluid`, `make_lattice`,
`make_rsa`, `separate_traps`, `traj_convert`, `event_galton`) are written to `bin/`.
`hyperGalton2D --version` must report `Box2D 3.2.0 (double)`. Options: `-DHYPERGALTON_NATIVE=OFF`
(no `-march=native`), `-DHYPERGALTON_STATIC=ON` (static executables), `-DCMAKE_BUILD_TYPE=Debug`
(address and undefined-behaviour sanitizers).

The external generators are built separately, under `external/build/`, without installing
anything:

    scripts/setup_external.sh                # hyper2D, and persistence2D if GUDHI is found
    scripts/setup_external.sh persistence2D  # only persistence2D (set GUDHI_DIR if needed)

A first run, with the canonical parameter file and the example obstacle arrangement:

    bin/hyperGalton2D --check examples/params.in
    mkdir -p runs/example && cd runs/example
    ../../bin/hyperGalton2D ../../examples/params.in

Reduced units everywhere: grain diameter d = 1, gravity g = 1, grain mass m = 1.

## Scripts and data

- `scripts/<stage>/`: arrangement generators (`make_arrays.py`), analyses and self-tests of each stage
  (`pilot`, `lx_series`, `topology`, `t1`, `t2`, `s1`, `x1`, `b1`, `b1c`, `t3` to `t8`, `local`, `hp2`,
  `hp3`, `r1`); `scripts/sweeps/*.toml`: the sweep definitions, run with `scripts/launch.py` (locally
  or as SLURM job arrays) and bundled for a cluster with `scripts/bundle.py`.
- `scripts/reproduce/`: the reproduction chain (`run_stage.sh`, `check_all.sh`, `compare_data.py`; see "Reproducing the paper").
- `data/<stage>/`: the tables the analyses produced for the paper (expected results; the scripts
  write them with the same names, see `scripts/hgpaths.py`).
- Some tables are compiled from the run outputs by `scripts/<stage>/tables.py` (`fluid_control`, `s1`,
  `b1`, `b1c`, `t3` to `t8`, `hp3`, `dense_flow`; each needs the results of its sweeps under `runs/`),
  and the summary table of Fig. 7 by `scripts/tables/make_effects.py` from the tables of the stages.
- Figures: `python3 scripts/figures/figures.py [1 ... 7 S1 S2]` draws the figures of the paper and of
  the supplement from `data/` alone into `figures/` (`--out DIR` or `HG_FIGURES` to change it; needs
  numpy, scipy and matplotlib). The sketch of Fig. 1 (`data/figure1/sketch_paths.dat`) comes from
  `scripts/figures/make_sketch.sh`. Fig. S1 also draws the digitised points of Bruno et al. when they
  are in `HG_BRUNO_DATA` (below); without them it shows our data alone and prints a notice.
- Locations are set in `scripts/hgpaths.py`: `HG_DATA` (default `data/`), `HG_RUNS` (`runs/`, where
  arrangements and sweep outputs go), `HG_BIN` and `HG_BIN_STATIC` (`bin/`, `bin-static/`), `HG_FIGURES`, and
  `HYPER2D`, `P2D` for the external programs (default: those built by `scripts/setup_external.sh`).
  Sweep files may use `${HG_RUNS}`, `${HG_BIN_STATIC}`, ... in their paths. `python3 scripts/hgpaths.py`
  prints the resolved locations.
- `data/claims.tsv` lists every number printed in the paper and its Supplemental Material (1817 rows):
  where it is printed, its kind (`data`, `param`, `count`, `bound`, `literature`, `derived`,
  `disagrees`, `untraced`) and, for the numbers that come from a table, the table, row and column that
  give it. `python3 scripts/tables/check_claims.py` checks each one against `data/` (`pass`, `near`,
  `mismatch`) and lists the claims no table of this repository holds (`untraced`); it exits with
  status 1 on a mismatch, and `--strict` also fails on `untraced` and `disagrees`. It is a `ctest` test.
- `data/manifests/arrays_sha256.tsv` has the `sha256_body` of every obstacle arrangement of the
  paper's stages, and `scripts/tables/array_manifest.py verify` compares regenerated arrangements
  with it; `data/manifests/README.md` says what is and is not checked.
- The digitised points of Figs. 2-5 of Bruno et al. (Eur. Phys. J. E 11, 131 (2003)) are not
  distributed; `data/g1_bruno2003/README.md` says how to supply them.

## Reproducing the paper

Three levels; `REPRODUCING.md` has the details of each, the cost of every stage and how the regenerated tables are compared with
`data/`, and `PROVENANCE.md` says which binaries, seeds and generators produced the archived results and where reproduction cannot be exact.

- **A. Figures from the tables** (seconds): `python3 scripts/figures/figures.py` draws every figure of the paper and of the Supplemental
  Material from `data/`.
- **B. Reduced check** (about 5 minutes on a workstation): `scripts/reproduce/check_all.sh` (`--quick`: about 2 minutes, part of `ctest` as
  `reproduce_quick`). It builds nothing; it runs small simulations of one arrangement per family and compares them with the expected
  tables within their statistical errors, regenerates a few arrangements and verifies them bit for bit against
  `data/manifests/arrays_sha256.tsv`, recomputes the tables that follow from other tables, checks every printed number
  (`scripts/tables/check_claims.py`), and draws the figures.
- **C. Full reproduction** (1173 core-hours: 1030 of simulation and 144 of arrangement generation, 9883 runs; `data/compute/ledger.tsv`):
  `scripts/reproduce/run_stage.sh STAGE` runs one stage (arrangements, sweeps, collection, analysis, comparison with `data/`), the stages
  in dependency order `fluid_control pilot lx_series topology t1 t2 s1 x1 b1 b1c t3 t4 t5 t6 t7 t8 local hp2 hp3 dense_flow r1 g1_bruno2003`.
  `-n` prints the commands without running, `-c` submits the sweeps to SLURM, `-s` only writes the batches. Tables that come from
  re-simulated trajectories agree with the archived ones statistically, not digit by digit (the dynamics is chaotic); the comparison
  says which rule it applied to each table.

## Licence

GPL-3.0 (see `LICENSE`). `src/sha256.cpp` comes from hyperuniform2D 2.2.0 (MIT licence, same
author).
