#!/usr/bin/env bash
# Run alongside the tuning queue. Each arm can start as soon as its rematch validates.
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
root=$base/tuning/a2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec 9>"$root/assessment.lock"
flock -n 9 || exit 0
until [[ -s $root/selected-grid/settings.csv ]]; do
    if [[ -s $root/queue.exit ]]; then exit 1; fi
    sleep 60
done
winner=$(awk -F, 'NR==1 {for(i=1;i<=NF;i++) if($i=="label") col=i} NR==2 {print $col}' "$root/ranking.csv")
assess() {
    local job=$1 cpus=$2 dir="$root/arms/$winner/$1"
    while [[ ! -s $dir/status ]] || ! grep -q 'exit=' "$dir/status"; do
        if [[ -s $root/queue.exit ]]; then return 1; fi
        sleep 60
    done
    grep -q 'complete exit=0' "$dir/status"
    systemd-run --user --scope --quiet -p MemoryMax=86G taskset -c "$cpus" \
        /usr/bin/time -v -o "$dir/assessment.time" uv run --no-project \
        --python work/a2/bin/python python scripts/arm_scores.py "$base" "$job" \
        >"$dir/assessment.log" 2>&1
}
assess chr2-left-t24 0-23 &
pids=("$!")
assess chr2-right-t40 24-63 &
pids+=("$!")
assess chr3-left-t34 64-97 &
pids+=("$!")
assess chr3-right-t30 98-127 &
pids+=("$!")
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
exit "$failed"
