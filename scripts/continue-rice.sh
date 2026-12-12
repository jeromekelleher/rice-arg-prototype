#!/usr/bin/env bash
# Continue after the two chr2 pilots. Run from the checkout on the Linux VM.
set -euo pipefail
cd "$(dirname "$0")/.."
base=../rice-data/run/dev
wait_validated() {
    until grep -q 'exit=' "$1/status"; do sleep 30; done
    grep -q 'complete exit=0' "$1/status"
}
infer() {
    echo "$(date -u -Is) Starting $*"
    systemd-run --user --scope --quiet -p MemoryMax=100G bash scripts/run-inference.sh "$@"
}
echo "$(date -u -Is) Waiting for validated chromosome 2 pilot"
wait_validated "$base/chr2-100000-t12"
size=$(uv run python scripts/scale_up.py "$base")
echo "$(date -u -Is) Selected $size"
infer 2 10000 4
if [[ $size != 100000 ]]; then
    infer 2 "$size" 12
fi
wait_validated ../rice-data/run/conversion/chr3
uv run python scripts/check_gaps.py ../rice-data/chr3.vcz
infer 3 "$size" 12
echo "$(date -u -Is) Complete"
