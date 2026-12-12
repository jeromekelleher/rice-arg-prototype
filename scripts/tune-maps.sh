#!/usr/bin/env bash
# One queue, including when run-arms invokes this again after baseline validation.
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
tune="$base/tuning"
root="$tune/a2"
mkdir -p "$root"
exec 9>"$root/queue.lock"
flock -n 9 || exit 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
runner=(uv run --no-project --python work/a2/bin/python)
"${runner[@]}" python -c 'import tsls; assert tsls.__version__ == "0.1.0a2"'
pilot=$base/chr2-100000-t12
ancestor=$root/ancestors
if [[ ! -s $tune/queries.npz ]]; then
    "${runner[@]}" python scripts/map_trials.py "$base"
fi
if [[ ! -d $ancestor ]]; then
    mkdir "$ancestor"
    sed -E "/^(output|workdir) =/s@$pilot@$ancestor@" "$pilot/run.toml" >"$ancestor/run.toml"
    nice -n 15 "${runner[@]}" tsinfer match "$ancestor/run.toml" -v -t 8 --cache-size 4096 \
        --group-stop 4183 >"$ancestor/run.log" 2>&1
    echo 0 >"$ancestor/exit"
fi
while [[ ! -s $ancestor/exit ]]; do sleep 15; done
grep -qx 0 "$ancestor/exit"
test -s "$ancestor/checkpoints/group_4182.trees"
trial() {
    local label=$1 out="$root/$1"
    if [[ ! -s $out/validation.json ]]; then
        nice -n 15 bash scripts/rematch.sh "$pilot" "$ancestor/checkpoints" 4182 "$out" "$label" 6 4096
    fi
    nice -n 15 "${runner[@]}" python scripts/panel_trials.py "$out" "$tune/queries.npz" "$out/scores" --fixed >"$out/score.log" 2>&1
}
wait_all() {
    local failed=0
    for pid in "$@"; do wait "$pid" || failed=1; done
    return "$failed"
}
pids=()
for label in default uniform nam-1 nam-0.1 nam-10; do
    trial "$label" &
    pids+=("$!")
done
wait_all "${pids[@]}"
winner=$("${runner[@]}" python scripts/panel_trials.py --rank "$root")
echo "$(date -u -Is) Best sample map $winner"
arm() {
    local job="$base/$1" group=$2 cpus=$3 threads=$4
    local out="$root/arms/$winner/$1"
    while ! grep -q 'exit=' "$job/status"; do sleep 30; done
    grep -q 'complete exit=0' "$job/status"
    test -s "$job/validation.json"
    if [[ ! -s $out/validation.json ]]; then
        taskset -c "$cpus" bash scripts/rematch.sh "$job" "$job/ancestor-checkpoint" "$group" "$out" "$winner" "$threads" 16384
    fi
    echo "$(date -u -Is) $1 rematch validated"
}
arm chr2-left-t24 7620 0-23 24 &
pids=("$!")
arm chr2-right-t40 8440 24-63 40 &
pids+=("$!")
arm chr3-left-t34 7906 64-97 34 &
pids+=("$!")
arm chr3-right-t30 10601 98-127 30 &
pids+=("$!")
nice -n 10 "${runner[@]}" python scripts/panel_trials.py "$root/$winner" "$tune/queries.npz" "$root/selected-grid" --workers 11 --thread &
pids+=("$!")
wait_all "${pids[@]}"
echo "$(date -u -Is) Arm rematches and pilot threading complete"
