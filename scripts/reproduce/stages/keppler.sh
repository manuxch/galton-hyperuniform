STAGE_DESC="keppler: exit distribution in the Galton board of Keppler et al. (2026), base configuration and four variants (Fig. S2; SI S1)"
STAGE_ARRAYS=0
STAGE_NEEDS="nothing; Table 1 of the paper to recompute the experimental column (data/keppler/README.md)"

stage_analyse() {
    run "$SCRIPTS/keppler/run.sh" "$HG_RUNS/keppler" "$JOBS"
    run "$PY" "$SCRIPTS/keppler/analyze.py" --runs "$HG_RUNS/keppler" --outdir "$HG_DATA/keppler"
}
