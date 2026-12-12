#!/usr/bin/env bash
# Attribute worker CPU, memory and disk counters to the arm in its command line.
set -eu
cd "$(dirname "$0")/../.."
while true; do
    for job in rice-data/run/dev/chr*-t*; do
        if [[ -f "$job/status" ]] && ! grep -q 'exit=' "$job/status"; then
            {
                date -u -Is
                for pid in $(pgrep -x 'tsinfer|python' || true); do
                    if grep -Fq "$job/" "/proc/$pid/cmdline" 2>/dev/null; then
                        ps -p "$pid" -o pid,etimes,time,pcpu,rss,nlwp,comm || true
                        grep -E 'read_bytes|write_bytes' "/proc/$pid/io" || true
                    fi
                done
                grep MemAvailable /proc/meminfo
            } >>"$job/resources.log"
        fi
    done
    sleep 30
done
