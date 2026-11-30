#!/usr/bin/env bash
# One element of a sweep job array (scripts/launch.py): runs lines INDEX*PER+1 .. INDEX*PER+PER of
# the task list TASKS, each the absolute path of a run directory holding params.in and
# params.sha256 (the hash that hyperGalton2D --check printed for it).
#
#   run_task.sh TASKS INDEX PER BINARY
#
# Per run: skipped if its stamp `done` carries the current parameter hash (resume); otherwise
# writes `started` (job, host, date), runs BINARY params.in, and writes `done` (hash, job, host,
# wall seconds) only if the program exited 0 and log.out records the same parameter hash and the
# final "# done:" line. A failure writes `failed`. A run killed by the time limit is left with
# `started` and nothing else: launch.py status reports it as truncated.
# Exit status: 0 if every run of the element is done, 1 otherwise.
set -uo pipefail

if [[ $# -ne 4 ]]; then
    sed -n 2,13p "$0"
    exit 2
fi
tasks=$1 index=$2 per=$3 bin=$4
first=$((index * per + 1))
last=$((first + per - 1))
job=${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-$index}
host=$(hostname)
mapfile -t dirs < <(sed -n "${first},${last}p" "$tasks")
status=0
for dir in "${dirs[@]}"; do
    [[ -z $dir ]] && continue
    if ! cd "$dir"; then
        status=1
        continue
    fi
    want=$(< params.sha256)
    if [[ -f done && $(head -n 1 done) == "$want" ]]; then
        continue
    fi
    rm -f done failed
    printf '%s %s %s\n' "$job" "$host" "$(date -Iseconds)" > started
    t0=$(date +%s)
    "$bin" params.in > stdout.txt 2> stderr.txt
    rc=$?
    if [[ $rc -eq 0 ]] && grep -qx "# params_sha256: $want" log.out && grep -q '^# done:' log.out; then
        printf '%s\n%s\n%s\n%s\n' "$want" "$job" "$host" "$(($(date +%s) - t0))" > done
    else
        printf 'exit %s, job %s, host %s, %s\n' "$rc" "$job" "$host" "$(date -Iseconds)" > failed
        status=1
    fi
done
exit $status
