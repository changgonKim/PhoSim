#!/usr/bin/env bash
# NGC 5907 step 2: 5 cases x NSUB sub-runs of 1e8 launched photons, distinct seed per sub-run, 3 in parallel.
# Seeds: smooth 5001.., s0p1 5101.., s0p5 5201.., s1p0 5301.., s2p0 5401.. (k = 1..NSUB). Restartable (runs.txt).
# Waits for the on-axis batch (pipeline/field9/onaxis/progress.log ALLDONE) so the machine runs 3 jobs at a time.
N=/home/irlab/Desktop/changgon/phosim/pipeline/ngc5907_phosim; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
NSUB=${1:-23}; L=$N/runs.txt; export N PIPE L
export PHOSIM_IMAGE_DIR=$N/scene
until grep -q ALLDONE $PIPE/field9/onaxis/progress.log 2>/dev/null; do sleep 30; done
one() { c=$1 k=$2; n=ngc_${c}_seed$k
  grep -q "^$n " $L 2>/dev/null && return
  [ -f $N/cat/ngc5907_1e+08_seed$k ] || python3 $N/make_ngc.py cat 1e8 $k > /dev/null
  tmp=$(mktemp -p $N .wrap_XXXX)
  $PIPE/run_phosim.sh $N/cat/ngc5907_1e+08_seed$k -c $PIPE/field9/cmd/cmd_field9_stopD -i $N/inst/ngc_$c --phosim v6.3 --no-events --foreground --tag $n > $tmp 2>&1
  rd=$(sed -n 's/^run dir : //p' $tmp | head -1); rm -f $tmp
  echo "$n $rd $N/inst/ngc_$c" >> $L
  echo "$(date '+%F %T') done $n exit $(cat $rd/exit_status)" >> $N/progress.log; }
export -f one
echo "$(date '+%F %T') START NSUB=$NSUB" >> $N/progress.log
declare -A BASE=( [smooth]=5000 [s0p1]=5100 [s0p5]=5200 [s1p0]=5300 [s2p0]=5400 )
for i in $(seq 1 $NSUB); do for c in smooth s0p1 s0p5 s1p0 s2p0; do echo "$c $((BASE[$c]+i))"; done; done | xargs -P 3 -L 1 bash -c 'one "$0" "$1"'
echo "$(date '+%F %T') ALLDONE" >> $N/progress.log
