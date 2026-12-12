#!/usr/bin/env bash
# Record process-level CPU, memory and disk counters for active inference stages.
set -eu
cd "$(dirname "$0")/../.."
while true; do
    for job in rice-data/run/dev/chr*-t*; do
        if [[ -f "$job/status" ]] && ! grep -q 'exit=' "$job/status"; then
            {
                date -u -Is
                ps -C tsinfer,python -o pid,etimes,time,pcpu,rss,nlwp,comm || true
                for pid in $(pgrep -x tsinfer || true); do
                    grep -E 'read_bytes|write_bytes' "/proc/$pid/io" || true
                done
                grep MemAvailable /proc/meminfo
            } >>"$job/resources.log"
        fi
    done
    sleep 30
done
