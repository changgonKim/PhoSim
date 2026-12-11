#!/usr/bin/env bash
# Show the status of a PhoSim run.
# Usage: status.sh [run_dir | run_name] [-n LINES]
#   default: the most recent run ($RUNS_ROOT/latest)
#   status.sh --list     list all runs with their state
RUNS_ROOT="${RUNS_ROOT:-/home/irlab/Desktop/changgon/phosim/runs}"
N=20
ARG=""
while [ $# -gt 0 ]; do
  case "$1" in
    -n) N="$2"; shift ;;
    --list)
      for d in "$RUNS_ROOT"/*/; do
        d=${d%/}; [ "$(basename "$d")" = latest ] && continue
        if [ -f "$d/exit_status" ]; then read rc el < "$d/exit_status"; s="done exit=$rc ${el}s"
        elif [ -f "$d/pid" ] && kill -0 "$(cat "$d/pid")" 2>/dev/null; then s="RUNNING"
        else s="stopped (no exit status)"; fi
        printf '%-60s %s\n' "$(basename "$d")" "$s"
      done; exit 0 ;;
    *) ARG="$1" ;;
  esac; shift
done

if [ -z "$ARG" ]; then RUN="$(readlink -f "$RUNS_ROOT/latest")"
elif [ -d "$ARG" ]; then RUN="$(readlink -f "$ARG")"
else RUN="$RUNS_ROOT/$ARG"; fi
[ -d "$RUN" ] || { echo "no such run: ${ARG:-latest}"; exit 1; }

echo "run: $RUN"
now=$(date +%s); start=$(cat "$RUN/start_epoch" 2>/dev/null || echo "")
if [ -f "$RUN/exit_status" ]; then
  read rc el < "$RUN/exit_status"
  if [ -f "$RUN/pid" ] && kill -0 "$(cat "$RUN/pid")" 2>/dev/null; then
    echo "state: phosim finished (exit $rc, ${el}s) — summarizing..."
  else
    echo "state: DONE  exit=$rc  elapsed=${el}s ($((el/60))m$((el%60))s)"
  fi
elif [ -f "$RUN/pid" ] && kill -0 "$(cat "$RUN/pid")" 2>/dev/null; then
  pid=$(cat "$RUN/pid")
  [ -n "$start" ] && echo "state: RUNNING  pid=$pid  elapsed=$((now-start))s ($(((now-start)/60))m$(((now-start)%60))s)" \
                  || echo "state: RUNNING  pid=$pid"
  echo "procs:"; ps -o pid,etime,pcpu,rss,comm --ppid "$pid" -p "$pid" 2>/dev/null | sed 's/^/  /'
  pgrep -a -f "raytrace|e2adc|trim|atmosphere|instrument" 2>/dev/null | grep -v pgrep | sed 's/^/  /' | head -5
else
  echo "state: STOPPED (no exit status — killed or crashed?)"
fi
echo "outputs: $(ls "$RUN/output" 2>/dev/null | wc -l) file(s) in output/"
echo "--- last $N lines of run.log"
tail -n "$N" "$RUN/run.log" 2>/dev/null
if [ -f "$RUN/summary.txt" ]; then echo "--- summary.txt"; cat "$RUN/summary.txt"; fi
