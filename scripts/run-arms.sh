#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
base=../rice-data/run/dev
failed=0
for region in 2-left 3-right 3-left 2-right; do
    out="$base/chr$region-t16"
    if [[ -s $out/validation.json ]] && grep -q 'complete exit=0' "$out/status"; then
        continue
    fi
    echo "$(date -u -Is) Starting $region"
    if ! systemd-run --user --scope --quiet -p MemoryMax=100G bash scripts/run-inference.sh "${region%-*}" "${region#*-}" 16; then
        echo "$(date -u -Is) Failed $region, see $out/run.log"
        failed=1
    fi
done
if ((failed)); then exit 1; fi
echo "$(date -u -Is) All four arms validated"
bash scripts/tune-maps.sh
