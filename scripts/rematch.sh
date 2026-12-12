#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
source_job=$1 saved=$2 group=$3 out=$4 treatment=$5 threads=$6 cache=$7
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
runner=(uv run --no-project --python work/a2/bin/python)
mkdir -p "$out"
exec >>"$out/run.log" 2>&1
stage=configure
finish() {
    local rc=$?
    echo "$(date -u -Is) $stage exit=$rc" | tee "$out/status"
}
trap finish EXIT
"${runner[@]}" python scripts/rematch.py "$source_job" "$saved" "$group" "$out" "$treatment" "$base/tuning"
cfg=$out/run.toml
step() {
    stage=$1
    shift
    echo "$(date -u -Is) $stage" | tee "$out/status"
    /usr/bin/time -v -o "$out/$stage.time" "${runner[@]}" "$@"
}
echo "$(date -u -Is) startup" >"$out/status"
bash scripts/profile-arms.sh "$out" &
if [[ ! -s $out/matched.trees ]]; then
    step match tsinfer match "$cfg" -v -t "$threads" --cache-size "$cache"
    grep -q "Resuming from group $group " "$out/run.log"
fi
if [[ ! -s $out/post.trees ]]; then
    step post tsinfer post-process "$cfg" -v --input "$out/matched.trees" --output "$out/post.trees"
fi
if [[ ! -s $out/result.trees ]]; then
    step augment tsinfer augment-sites "$cfg" -v --input "$out/post.trees" --output "$out/result.trees"
fi
step validate python scripts/check_rice.py "$out" "$base/panel.json"
stage=complete
