#!/usr/bin/env bash
# Sample only the tsinfer processes for the supplied arm directories.
set -eu
cd "$(dirname "$0")/.."
profile_arm() {
    local job=$1 pid progress phase last_phase="" next_profile=0
    local events=task-clock,cycles,instructions,cache-misses,context-switches
    while ! grep -q 'exit=' "$job/status"; do
        for pid in $(pgrep -x tsinfer || true); do
            grep -Fqxz "$job/run.toml" "/proc/$pid/cmdline" 2>/dev/null || continue
            progress=$(tail -c 32768 "$job/run.log" | tr '\r' '\n' |
                grep -E 'Pass 1: site stats|Interval [0-9]+: .*%\||Group (index )?[0-9]+ (progress|done|\()' |
                tail -1)
            phase=$(awk '{print $2}' "$job/status")
            case "$phase:$progress" in
                ancestors:*"site stats"*) phase=stats ;;
                ancestors:*"loading sites: 100%"*) phase=after-load ;;
                ancestors:*"loading sites"*) phase=load ;;
                ancestors:*"bounds:"*) phase=bounds ;;
                match:*" progress:"*) phase=long-group ;;
            esac
            echo "$(date -u -Is) pid=$pid $phase $progress"
            if [[ $phase != "$last_phase" || $SECONDS -ge $next_profile ]]; then
                # Streaming perf headers can fail with many worker threads.
                local scratch
                scratch=$(mktemp -d)
                if sudo -n perf record -p "$pid" -e cycles:u -F 49 -o "$scratch/perf.data" -- sleep 8 &&
                    sudo -n perf report -i "$scratch/perf.data" --stdio --percent-limit 1 --no-children |
                        grep -E '^ *[0-9]+\.[0-9]+%'; then
                    last_phase=$phase
                    next_profile=$((SECONDS + 600))
                fi
                if [[ -f $scratch/perf.data ]]; then
                    unlink "$scratch/perf.data"
                fi
                rmdir "$scratch"
            fi
            sudo -n perf stat -x, -p "$pid" -e "$events" -- sleep 10 || true
            break
        done
        sleep 45
    done
    cat "$job/status"
}
sudo -n perf version
for directory in "$@"; do
    job_path=$(realpath -e "$directory")
    profile_arm "$job_path" >>"$job_path/perf.log" 2>&1 &
done
wait
