# Manifests

`arrays_sha256.tsv` lists the `sha256_body` of every obstacle arrangement of the stages of paper 1 (3723 files: pilot, lx_series, t1, s1,
b1, b1c, fluid_control, t3, t4, t5, t6, t7, t8; every `.obs` file under the directory of the stage, including the intermediate patterns
of the fluid fits in `pilot`). The columns are the stage, the name of the file relative to the directory of its stage, and the hash.
The hash is that of the body of the file (the `x y` records after the header, no normalisation), the value the header declares and the
simulator verifies.

    scripts/tables/array_manifest.py verify DIR --stage t1 [--complete]     # arrangements regenerated into DIR
    scripts/tables/array_manifest.py verify DIR --any                       # only that every hash is listed

`verify` recomputes the hash of every file, checks it against its own header and against the manifest, and exits with status 1 on a
difference. Whether a regenerated arrangement is bit-identical to the one of the study depends on the generator and its version: the
stealthy patterns come from `external/hyperuniform2D` (pinned, built by `scripts/setup_external.sh`), the RSA, matched-fluid, lattice and
trap-separated generators from `src/`; the manifest is the reference for that comparison, and a difference is reported, not assumed away.
The generators of `src/` give the same file for a fixed seed (tests `rsa`, `matched_fluid`, `array_manifest_py`).

## Why there is no `expected_run_hashes.tsv`

The provenance of a run (git hash, parameter hash, Box2D version, seed and `sha256_body` of its obstacle file) is written in the header
of its trajectory file, together with the hash of the body of that file. An expected value of that body hash is meaningful only for the
binary that wrote it: the static binaries of the stages were built at different times from different commits of the code, and the trajectories are chaotic, so a
rebuilt binary with another compiler or flags gives a different (equally valid) trajectory. The trajectory files are not distributed
(they are too large), and the tables of `data/` hold only the numbers derived from them, not the per-run provenance. A table of
expected hashes would therefore check the binary rather than the physics. What is checked instead is that the same seed gives the same
output with the same binary (`simulation`, `board`, `dense` tests) and that every printed number agrees with the
tables (`scripts/tables/check_claims.py`).
