#!/usr/bin/env bash
# Keep the last ancestor checkpoint before the runner rotates it out.
set -eu
cd "$(dirname "$0")/../../rice-data/run/dev"
retain() {
    local job=$1 group=$2
    local source="$job/checkpoints" saved="$job/ancestor-checkpoint"
    mkdir -p "$saved"
    for file in match-jobs.json "group_$group.trees"; do
        while [[ ! -s "$source/$file" ]]; do
            if grep -q 'exit=' "$job/status"; then
                echo "Missing $job/$file" >&2
                return 1
            fi
            sleep 15
        done
        if [[ ! -e "$saved/$file" ]]; then
            ln "$source/$file" "$saved/$file"
        fi
    done
    echo "$(date -u -Is) Retained $job group $group"
}
retain chr2-left-t24 7620 &
retain chr3-left-t34 7906 &
retain chr2-right-t40 8440 &
retain chr3-right-t30 10601 &
wait
