#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
data=$(realpath ../rice-data)
base="$data/run/dev"
chrom=$1
size=$2
threads=${3:-16}
out="$base/chr$chrom-$size-t$threads"
mkdir "$out"
exec >>"$out/run.log" 2>&1
stage=setup
trap 'rc=$?; echo "$(date -u -Is) $stage exit=$rc" | tee "$out/status"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
step() {
    stage=$1
    shift
    echo "$(date -u -Is) $stage" | tee "$out/status"
    /usr/bin/time -v -o "$out/$stage.time" uv run "$@"
}
args=()
case "$size" in
    left|right) args=(--arm "$size") ;;
    full) ;;
    *) args=(--count "$size") ;;
esac
cfg="$out/run.toml"
step configure python scripts/infer_rice.py "$data/chr$chrom.vcz" "$base/panel.json" "$out" "${args[@]}"
step ancestors tsinfer infer-ancestors "$cfg" -v --progress -t "$threads" --genotype-encoding "$(cat "$out/encoding")"
cache=256
if [[ $size == full || $size == left || $size == right ]] || ((size > 250000)); then
    cache=16384
elif ((size > 10000)); then
    cache=4096
fi
step match tsinfer match "$cfg" -v -t "$threads" --cache-size "$cache"
step post tsinfer post-process "$cfg" -v --input "$out/matched.trees" --output "$out/post.trees"
step augment tsinfer augment-sites "$cfg" -v --input "$out/post.trees" --output "$out/result.trees"
step validate python scripts/check_rice.py "$out" "$base/panel.json"
stage=complete
