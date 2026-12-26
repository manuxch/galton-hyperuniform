STAGE_DESC="videos: Online Resources 1 and 2, and the final state drawn in Fig. 6 (videos need ffmpeg; about 3 GB of temporary frames)"
STAGE_ARRAYS=0
STAGE_NEEDS="t1 and b1 (arrangements)"

stage_analyse() {
    local o=$HG_RUNS/videos r
    run "$PY" "$SCRIPTS/videos/run_frames.py" --out "$o" --jobs "$JOBS"
    for r in triangular stealthy fluid rsa; do run "$PY" "$SCRIPTS/videos/tracks.py" "$o/source_$r" "$o/source_$r/tracks.npz" --workers "$JOBS"; done
    run mkdir -p "$HG_DATA/videos"
    run rm -f "$HG_DATA/videos/final_state.npz"
    run "$PY" "$SCRIPTS/videos/source_flow.py" final "$HG_DATA/videos/final_state.npz" --runs "$o"
    if command -v ffmpeg > /dev/null; then
        run "$PY" "$SCRIPTS/videos/dense_flow.py" "$o/online_resource_1.mp4" --runs "$o" --workers "$JOBS"
        runsh "rm -rf '$o/chunks'"
        run "$PY" "$SCRIPTS/videos/source_flow.py" video "$o/online_resource_2.mp4" --runs "$o" --workers "$JOBS"
    else
        echo "note: ffmpeg is not installed: the two videos were not made"
    fi
}
