#!/usr/bin/env bash
# Run only after all four production outputs validate.
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
tune="$base/tuning"
for region in 2-left 3-right 3-left 2-right; do
    grep -q 'complete exit=0' "$base/chr$region-t16/status"
    test -s "$base/chr$region-t16/validation.json"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
score() {
    uv run --no-project --python work/impute-env/bin/python python scripts/score_maps.py "$tune" "$1" "$2"
}
uv run python scripts/map_trials.py "$base"
score default "$base/chr2-100000-t12"
for label in uniform nam-1 nam-0.1 nam-10; do
    echo "$(date -u -Is) Starting 100K $label"
    out="$tune/$label"
    uv run python scripts/map_trials.py "$base" --treatment "$label"
    cfg="$out/run.toml"
    {
        uv run tsinfer match "$cfg" -v -t 16 --cache-size 4096
        uv run tsinfer post-process "$cfg" -v --input "$out/matched.trees" --output "$out/post.trees"
        uv run tsinfer augment-sites "$cfg" -v --input "$out/post.trees" --output "$out/result.trees"
        uv run python scripts/check_rice.py "$out" "$base/panel.json"
    } >"$out/run.log" 2>&1
    score "$label" "$out"
done
echo "$(date -u -Is) Tuning complete"
cat "$tune/ranking.csv"
