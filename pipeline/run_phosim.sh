#!/usr/bin/env bash
# Remote-friendly PhoSim runner.
#
# Usage:
#   run_phosim.sh <catalog> -c <command> -i <instrument> [extra phosim args] [wrapper flags]
#
# Wrapper flags (consumed here, not passed to phosim):
#   --keep-gui     keep --ds9/--visualize (only honoured when $DISPLAY is set).
#                  NOTE: --visualize opens a VTK window that blocks until closed.
#   --events       force the photon event file (*_r_*.fits, ~0.7 GB) ON without the GUI:
#                  phosim gets a copy of the command file (run dir: cmd_events.txt)
#                  with "eventfile 1".
#   --no-events    force the event file OFF: phosim gets a copy (run dir: cmd_noevents.txt)
#                  with "eventfile 0" (existing eventfile line replaced, or appended).
#                  Saves ~0.7 GB per run. Mutually exclusive with --events.
#                  Without either flag the command file's own eventfile setting is used.
#                  The original command file in the repo is never modified.
#   --foreground   run in the foreground instead of nohup/background.
#   --tag NAME     append NAME to the run directory name.
#   --phosim TREE  PhoSim tree to use: v5 | v5.6.1 (default), v6 | v6.3 (phosim-v6.3, v6.3.1),
#                  or a path to any PhoSim directory. Overrides $PHOSIM_DIR.
#
# Each run goes to  $RUNS_ROOT/<YYYYmmdd_HHMMSS>_<instrument>[_tag]/  containing:
#   cmd.txt  run.log  pid  exit_status  output/  work/  summary.txt  png/
#   command.txt (verbatim copy of -c file)  [cmd_events.txt | cmd_noevents.txt]
#   cmd.txt and summary.txt record whether the event file was on or off.
#
# Env overrides: PHOSIM_DIR, RUNS_ROOT, PHOSIM_PY

set -u
PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PHOSIM_DIR="${PHOSIM_DIR:-/home/irlab/Desktop/changgon/phosim/phosim-github/phosim_release}"
RUNS_ROOT="${RUNS_ROOT:-/home/irlab/Desktop/changgon/phosim/runs}"
PHOSIM_PY="${PHOSIM_PY:-/home/irlab/.pyenv/versions/phosim/bin/python}"

usage() { sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-1}"; }
[ $# -eq 0 ] && usage 1
case "${1:-}" in -h|--help) usage 0;; esac

KEEP_GUI=0; EVENTS=0; FOREGROUND=0; TAG=""
INSTRUMENT=""; COMMAND_FILE=""; CATALOG=""
PASS=()          # args passed to phosim
STRIPPED=()
while [ $# -gt 0 ]; do
  case "$1" in
    --keep-gui)   KEEP_GUI=1 ;;
    --events)     [ $EVENTS -eq -1 ] && { echo "run_phosim: --events and --no-events are mutually exclusive" >&2; exit 1; }; EVENTS=1 ;;
    --no-events)  [ $EVENTS -eq 1 ] && { echo "run_phosim: --events and --no-events are mutually exclusive" >&2; exit 1; }; EVENTS=-1 ;;
    --foreground) FOREGROUND=1 ;;
    --tag)        TAG="$2"; shift ;;
    --phosim)
        case "$2" in
          v5|v5.6|v5.6.1|default) PHOSIM_DIR=/home/irlab/Desktop/changgon/phosim/phosim-github/phosim_release ;;
          v6|v6.3|v6.3.1)         PHOSIM_DIR=/home/irlab/Desktop/changgon/phosim/phosim-v6.3 ;;
          *) [ -d "$2" ] && PHOSIM_DIR="$(cd "$2" && pwd)" || { echo "run_phosim: unknown --phosim '$2'" >&2; exit 1; } ;;
        esac
        shift ;;
    --ds9|--visualize) STRIPPED+=("$1") ;;
    -i|--instrument) INSTRUMENT="$2"; shift ;;
    --instrument=*)  INSTRUMENT="${1#*=}" ;;
    -c|--command)    COMMAND_FILE="$2"; shift ;;
    --command=*)     COMMAND_FILE="${1#*=}" ;;
    -o|--output|-w|--work|--output=*|--work=*)
        echo "run_phosim: -o/-w are set by the wrapper; ignoring '$1'" >&2
        case "$1" in --*=*) ;; *) shift ;; esac ;;
    -*)
        PASS+=("$1")
        # options of phosim.py that take a value
        case "$1" in -p|-t|-b|-d|-s|-g|-u|-e) PASS+=("$2"); shift ;; esac ;;
    *)  if [ -z "$CATALOG" ]; then CATALOG="$1"; else PASS+=("$1"); fi ;;
  esac
  shift
done

[ -z "$CATALOG" ] && { echo "run_phosim: missing <catalog>" >&2; exit 1; }
[ -z "$INSTRUMENT" ] && { echo "run_phosim: missing -i <instrument>" >&2; exit 1; }

cd "$PHOSIM_DIR" || { echo "run_phosim: cannot cd to $PHOSIM_DIR" >&2; exit 1; }
[ -f "$CATALOG" ] || { echo "run_phosim: catalog not found: $CATALOG" >&2; exit 1; }
[ -d "data/$INSTRUMENT" ] || [ -d "$INSTRUMENT" ] || { echo "run_phosim: instrument dir not found: data/$INSTRUMENT" >&2; exit 1; }
[ -z "$COMMAND_FILE" ] || [ -f "$COMMAND_FILE" ] || { echo "run_phosim: command file not found: $COMMAND_FILE" >&2; exit 1; }

STAMP="$(date +%Y%m%d_%H%M%S)"
INST_NAME="$(basename "${INSTRUMENT%/}")"
RUN_DIR="$RUNS_ROOT/${STAMP}_${INST_NAME}${TAG:+_$TAG}"
mkdir -p "$RUN_DIR/output" "$RUN_DIR/work" "$RUN_DIR/png" || exit 1

# GUI options
GUI_ARGS=()
GUI_NOTE=""
if [ ${#STRIPPED[@]} -gt 0 ]; then
  if [ $KEEP_GUI -eq 1 ] && [ -n "${DISPLAY:-}" ]; then
    GUI_ARGS=("${STRIPPED[@]}"); GUI_NOTE="kept ${STRIPPED[*]} (DISPLAY=$DISPLAY)"
  else
    GUI_NOTE="stripped ${STRIPPED[*]} (use --keep-gui to keep; --events for the event file)"
  fi
fi

# command file: verbatim copy for the record; with --events/--no-events phosim gets a
# modified copy in the run dir. The original in the repo is never touched.
# write_eventfile SRC DST VALUE: replace every "eventfile ..." line with "eventfile VALUE",
# or append one if there is none.
write_eventfile() {
  local src="$1" dst="$2" val="$3"
  if [ -n "$src" ]; then
    if grep -qE '^[[:space:]]*eventfile([[:space:]]|$)' "$src"; then
      sed -E "s/^[[:space:]]*eventfile([[:space:]].*)?\$/eventfile $val/" "$src" > "$dst"
    else
      { cat "$src"; [ -n "$(tail -c1 "$src")" ] && echo; echo "eventfile $val"; } > "$dst"
    fi
  else
    echo "eventfile $val" > "$dst"
  fi
}

CMD_ARGS=()
[ -n "$COMMAND_FILE" ] && cp "$COMMAND_FILE" "$RUN_DIR/command.txt"
case $EVENTS in
  1)  write_eventfile "$COMMAND_FILE" "$RUN_DIR/cmd_events.txt" 1
      CMD_ARGS=(-c "$RUN_DIR/cmd_events.txt")
      EVENTS_NOTE="ON (--events: eventfile 1 in cmd_events.txt)" ;;
  -1) write_eventfile "$COMMAND_FILE" "$RUN_DIR/cmd_noevents.txt" 0
      CMD_ARGS=(-c "$RUN_DIR/cmd_noevents.txt")
      EVENTS_NOTE="OFF (--no-events: eventfile 0 in cmd_noevents.txt)" ;;
  *)  [ -n "$COMMAND_FILE" ] && CMD_ARGS=(-c "$COMMAND_FILE")
      # phosim.py uses the last line containing "eventfile"; --visualize also turns it on
      ev=""; [ -n "$COMMAND_FILE" ] && ev=$(grep -E '^[[:space:]]*eventfile' "$COMMAND_FILE" | tail -1 | awk '{print $2}')
      if [ ${#GUI_ARGS[@]} -gt 0 ] && printf '%s\n' "${GUI_ARGS[@]}" | grep -qx -- --visualize; then
        EVENTS_NOTE="ON (--visualize kept)"
      elif [ -n "$ev" ] && [ "${ev%%.*}" != 0 ]; then
        EVENTS_NOTE="ON (command file: eventfile $ev)"
      else
        EVENTS_NOTE="OFF (command file: ${ev:+eventfile $ev}${ev:-no eventfile line})"
      fi ;;
esac

PHOSIM_CMD=(./phosim "$CATALOG" "${CMD_ARGS[@]}" -i "$INSTRUMENT"
            -o "$RUN_DIR/output" -w "$RUN_DIR/work" "${PASS[@]}" "${GUI_ARGS[@]}")

{
  echo "# run_phosim $(date '+%F %T')"
  echo "# phosim dir: $PHOSIM_DIR (branch $(git -C "$PHOSIM_DIR" rev-parse --abbrev-ref HEAD 2>/dev/null), $(git -C "$PHOSIM_DIR" rev-parse --short HEAD 2>/dev/null))"
  echo "# host: $(hostname)  nproc: $(nproc)"
  [ -n "$GUI_NOTE" ] && echo "# gui: $GUI_NOTE"
  echo "# events: $EVENTS_NOTE"
  printf 'cd %q && ' "$PHOSIM_DIR"; printf '%q ' "${PHOSIM_CMD[@]}"; echo
} > "$RUN_DIR/cmd.txt"

# Runner executed (in background) — writes exit status, then summarizes.
RUNNER="$RUN_DIR/.runner.sh"
{
  echo '#!/usr/bin/env bash'
  printf 'cd %q || exit 1\n' "$PHOSIM_DIR"
  echo 'START=$(date +%s); echo "$START" > '"$(printf %q "$RUN_DIR/start_epoch")"
  echo 'echo "=== phosim started $(date "+%F %T")"'
  printf '%q ' "${PHOSIM_CMD[@]}"; echo
  echo 'RC=$?; END=$(date +%s)'
  echo 'echo "=== phosim finished $(date "+%F %T") exit=$RC elapsed=$((END-START))s"'
  printf 'echo "$RC $((END-START))" > %q\n' "$RUN_DIR/exit_status"
  printf '%q %q %q --exit "$RC" --elapsed "$((END-START))" || echo "=== summarize.py failed"\n' \
         "$PHOSIM_PY" "$PIPE_DIR/summarize.py" "$RUN_DIR"
  echo 'echo "=== done $(date "+%F %T")"'
  printf 'rm -f %q\n' "$RUN_DIR/pid"
} > "$RUNNER"
chmod +x "$RUNNER"
ln -sfn "$RUN_DIR" "$RUNS_ROOT/latest"

echo "run dir : $RUN_DIR"
[ -n "$GUI_NOTE" ] && echo "gui     : $GUI_NOTE"
echo "events  : $EVENTS_NOTE"
echo "command : $(tail -1 "$RUN_DIR/cmd.txt")"

if [ $FOREGROUND -eq 1 ]; then
  echo $$ > "$RUN_DIR/pid"
  "$RUNNER" 2>&1 | tee "$RUN_DIR/run.log"
else
  # setsid: survive the parent session / remote disconnect
  nohup setsid "$RUNNER" > "$RUN_DIR/run.log" 2>&1 < /dev/null &
  echo $! > "$RUN_DIR/pid"
  echo "started : pid $(cat "$RUN_DIR/pid") (background). Check with: $PIPE_DIR/status.sh"
fi
