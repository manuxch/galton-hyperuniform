# galton-hyperuniform

Code to reproduce the simulations, the analysis and the figures of

> C. M. Carlevaro, *Falling grains feel the local order of obstacles, not their hyperuniformity*, submitted to *Granular Matter* (2026).

It contains the simulator `hyperGalton2D` (discs that fall under gravity through a two-dimensional channel of circular obstacles, with the contacts
of Box2D 3.2), the generators of the obstacle arrays (stealthy hyperuniform, matched fluid, perturbed and triangular lattices, RSA), the
definition of every simulation, the analysis and figure scripts, and the tables from which the figures are drawn. The obstacle arrays are
deposited in Zenodo, <https://doi.org/10.5281/zenodo.25671139>. The trajectories are not distributed because of their size; they are
regenerated with the scripts of this repository.

| To do this | Run | Time |
|---|---|---|
| draw the figures of the paper from the tables of `data/` | `python3 scripts/figures/figures.py` | 15 s |
| check the installation with a reduced version of the whole chain | `scripts/reproduce/check_all.sh` | 5 min |
| repeat a study from the beginning (arrays, simulations, analysis) | `scripts/reproduce/run_stage.sh STAGE` | 1 to 330 core-hours |

## From the paper to the code

| Figure | File | Stages |
|---|---|---|
| 1 | `fig1_system.pdf` | `t1`, `fluid_control`; the sketch: `scripts/figures/make_sketch.sh`, `make_v_traps.py` |
| 2 | `gm2_dispersion.pdf` | `pilot`, `t1` |
| 3 | `gm3_widths.pdf` | `lx_series` |
| 4 | `gm4_memory.pdf` | `ac` (a, b), `x1` (c, d) |
| 5 | `gm5_transmission.pdf` | `b1` |
| 6 | `fig_ex_lastframe.png` | `videos` |
| 7 | `gm7_piles.pdf` | `b1` |
| 8 | `gm8_origin.pdf` | `b1c`, `t4` to `t8`, `local`, `hp3`, `dense_flow` |
| S1 | `figS1_contact.pdf` | `g1_bruno2003` |
| S2 | `figS_keppler.pdf` | `keppler` |
| S3 | `figS2_fluid_potential.pdf` | `fluid_control` |
| S4 | `fig_descriptors.pdf` | `t1`, `topology` |
| S5 | `gmS_trapped_sigma.pdf` | `pilot`, `t1` |
| S6 | `fig3_self_averaging.pdf` | `lx_series` |
| S7 | `gmS_exit_width.pdf` | `s1` |
| S8 | `fig4_t2.pdf` | `t2` |
| S9 | `fig_size_window.pdf` | `b1` |
| Online Resources 1, 2 | `online_resource_1.mp4`, `online_resource_2.mp4` | `videos` |

The remaining results of the Supplementary Information come from `ks` (S6), `r1` (S13), `ex` (S14) and `crossing_field` (S15), and its last table
from `scripts/tables/make_runs_table.py`. `scripts/reproduce/run_stage.sh list` gives the content of every stage.

Names in the code and in the paper: *arrangement* is an obstacle array; *family* or *class*, a type of array; *block* is n_b, the mean number of
passages that a trapped grain closes; *triplets* (`tri`, `tri_share`) is phi_3, the fraction of traps with a third obstacle next to one of the two that
support the grain; *pile* is the pile fraction; `T_inf` the steady transmission; *dilute* runs are those of single (non-interacting) grains; `tlo` is
the fluid with both n_b and phi_3 lowered.

## Requirements

Debian testing packages:

    sudo apt install g++ cmake git python3-numpy python3-scipy python3-matplotlib libboost-dev ffmpeg texlive-fonts-extra

(C++20 compiler, CMake >= 3.21, Python >= 3.11. `ffmpeg` is needed only for the two videos, and `texlive-fonts-extra` only for the
font Iwona of Fig. 6, which is otherwise drawn with DejaVu Sans.) Not packaged in Debian, and not installed by
anything in this repository:

- **Box2D 3.2.0**, built with double-precision positions. CMake fetches the official tag `v3.2.0`
  from <https://github.com/erincatto/box2d> and builds it inside the build tree, so the first
  configure needs network access. To build offline, give CMake a checkout of that tag with
  `-DFETCHCONTENT_SOURCE_DIR_BOX2D=/path/to/box2d`, or a tree you built yourself with
  `-DBOX2D_ROOT=/path/to/box2d` (its double-precision build tree is expected in
  `${BOX2D_ROOT}/build-double`, or give `-DBOX2D_BUILD_DIR`). The configuration refuses a
  single-precision Box2D build.
- **GUDHI** headers (>= 3.10), needed only to build `persistence2D` (trap depths, stages T2 and KS, and the crossing field); `libboost-dev`
  provides the Boost headers it also needs. The Python module `gudhi` 3.13.0 (from pip) is needed
  only for the T2 cross-check and for the `cells` descriptor of the HP2 analysis.

## Get the code

    git clone --recurse-submodules https://github.com/manuxch/galton-hyperuniform
    cd galton-hyperuniform

(or `git submodule update --init` in an existing clone). The submodules in `external/` are the
generators written by the same author and pinned to the versions used for the paper:
`hyperuniform2D` (tag `v2.2.0`, MIT licence) and `persistence2D` (tag `v1.1.0`; the depths of the 125 626 traps of the Lx series are
the same with `v0.4.2`, the version first used).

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

- `scripts/<stage>/`: generators of arrangements (`make_arrays.py`) and analyses of each stage; `scripts/sweeps/*.toml`: the definition of the
  simulations, run with `scripts/launch.py` (locally or as SLURM job arrays) and bundled for a cluster with `scripts/bundle.py`.
- `scripts/reproduce/`: the reproduction chain (`run_stage.sh`, `check_all.sh`, `compare_data.py`).
- `data/<stage>/`: the tables that the analyses produced for the paper; the scripts write them again with the same names.
- `data/figure1/`: the five arrangements of Fig. 1, their V traps and the paths of the sketch. The 3723 obstacle files of the paper are not
  in this repository but in Zenodo (see [Obstacle arrays](#obstacle-arrays)); `data/manifests/arrays_sha256.tsv` has the hash of each one.
- `data/videos/final_state.npz`: the last frame of the runs of Online Resource 2, from which Fig. 6 is drawn.
- `data/compute/ledger.tsv`: runs, grains and core-hours of every study.
- `scripts/figures/figures.py [1 ... 8 S1 ... S9]` writes the figures to `figures/` (`--out DIR` or `HG_FIGURES` to change it).
- Locations are set in `scripts/hgpaths.py`: `HG_DATA` (default `data/`), `HG_RUNS` (`runs/`, where
  arrangements and simulation outputs go), `HG_BIN` and `HG_BIN_STATIC` (`bin/`, `bin-static/`), `HG_FIGURES`, and
  `HYPER2D`, `P2D` for the external programs (default: those built by `scripts/setup_external.sh`).
  `python3 scripts/hgpaths.py` prints the resolved locations.

Data of other authors are not distributed. The points of Figs. 2 to 5 of Bruno et al., Eur. Phys. J. E 11, 131 (2003), and Table 1 of
Keppler et al., J. Eng. Mech. 152(4), 04026003 (2026), are needed only to repeat the two comparisons with experiments;
`data/g1_bruno2003/README.md` and `data/keppler/README.md` say how to supply them. Without the first, Fig. S1 shows our results alone.

## Obstacle arrays

All the arrays of the paper are in the archive `obstacle-arrays-1.0.0.tar.xz` of <https://doi.org/10.5281/zenodo.25671139> (490 MB unpacked,
CC BY 4.0). With them a stage starts from exactly the same arrays on any processor, and the step that generates them can be skipped:

    mkdir -p runs && tar -xJf obstacle-arrays-1.0.0.tar.xz -C runs arrays
    python3 scripts/tables/array_manifest.py verify runs/arrays/t1 --stage t1 --complete
    scripts/reproduce/run_stage.sh pilot sweep collect
    scripts/reproduce/run_stage.sh t1 sweep collect analyse compare

`REPRODUCING.md` says which stages each one needs (here, `t1` uses runs of `pilot`).

## Reproducing the paper

`REPRODUCING.md` describes the three levels (figures from the tables, reduced check, complete reproduction), the cost of each stage and how
the regenerated tables are compared with `data/`. `PROVENANCE.md` says which binaries, seeds and generators produced the results and
where the reproduction cannot be exact: the dynamics is chaotic, so a table obtained from new simulations agrees with the one in `data/`
within its statistical errors, not digit by digit. The complete reproduction takes 1236 core-hours (1092 of simulation in 10 816 runs, 144 of
generation of arrays).

## Citation

`CITATION.cff` has the reference of this software. If you use it, please cite the paper too. The obstacle arrays have their own reference,
<https://doi.org/10.5281/zenodo.25671139>.

## Licence

GPL-3.0 (see `LICENSE`). `src/sha256.cpp` comes from hyperuniform2D 2.2.0 (MIT licence, same
author).
