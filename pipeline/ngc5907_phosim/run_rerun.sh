#!/usr/bin/env bash
# Reruns of the sub-runs listed in rejected.txt, with new seeds (base + 50 + k), 3 in parallel. Uses one() from run_ngc.sh.
N=/home/irlab/Desktop/changgon/phosim/pipeline/ngc5907_phosim
eval "$(sed -n '/^N=/,/^export -f one/p' $N/run_ngc.sh)"
echo "$(date '+%F %T') RERUN START $*" >> $N/progress.log
printf '%s\n' "$@" | tr ':' ' ' | xargs -P 3 -L 1 bash -c 'one "$0" "$1"'
echo "$(date '+%F %T') RERUN DONE" >> $N/progress.log
