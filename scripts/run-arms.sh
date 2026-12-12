#!/usr/bin/env bash
# The 128-core VM has two sockets with contiguous CPU IDs 0-63 and 64-127.
set -euo pipefail
cd "$(dirname "$0")/.."
base=../rice-data/run/dev
run_arm() {
    local region=$1 first=$2 last=$3 memory=$4
    local threads=$((last - first + 1))
    local out="$base/chr$region-t$threads"
    if [[ -s $out/validation.json ]] && grep -q 'complete exit=0' "$out/status"; then
        return 0
    fi
    echo "$(date -u -Is) Starting $region on CPUs $first-$last"
    systemd-run --user --scope --quiet -p MemoryMax="$memory" \
        taskset -c "$first-$last" bash scripts/run-inference.sh \
        "${region%-*}" "${region#*-}" "$threads"
}
pids=()
run_arm 2-left 0 23 96G &
pids+=("$!")
run_arm 2-right 24 63 132G &
pids+=("$!")
run_arm 3-left 64 97 120G &
pids+=("$!")
run_arm 3-right 98 127 112G &
pids+=("$!")
failed=0
for pid in "${pids[@]}"; do
    wait "$pid" || failed=1
done
if ((failed)); then
    echo "$(date -u -Is) At least one arm failed, check individual logs"
    exit 1
fi
echo "$(date -u -Is) All four arms validated"
bash scripts/tune-maps.sh
