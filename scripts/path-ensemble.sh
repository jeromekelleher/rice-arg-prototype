#!/usr/bin/env bash
set -euo pipefail
python=${TSLS_PYTHON:-../tskit-dev/tsls/.venv/bin/python}
pids=()
for first in 0 8 16 24; do
    "$python" experiments/ensemble.py --first "$first" --stop "$((first+8))" >"work/ensemble-$first.log" 2>&1 &
    pids+=("$!")
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
if [[ "$status" != 0 ]]; then exit "$status"; fi
"$python" experiments/ensemble.py --summarize-only --draws 32
