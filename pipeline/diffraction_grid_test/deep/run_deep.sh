#!/usr/bin/env bash
# Deep 600 nm on-axis option-D run with the 4x pupil screen: 10 runs x 2.84e7 launched (vistime 390800 = 4 x the 7.10e6 run),
# seeds 3001-3010, 3 in parallel. Instrument: diffraction_grid_test/inst/F5_600_smooth_scr4x (unchanged); command file
# pipeline/field9/cmd/cmd_field9_stopD (eventfile 0). Usage: run_deep.sh [seed ...]  (default 3001-3010)
T=/home/irlab/Desktop/changgon/phosim/pipeline/diffraction_grid_test; P=/home/irlab/Desktop/changgon/phosim/pipeline; D=$T/deep
one() { s=$1; $P/run_phosim.sh $D/cat/val600_scr4x_deep_seed$s -c $P/field9/cmd/cmd_field9_stopD -i $T/inst/F5_600_smooth_scr4x \
    --phosim v6.3 --no-events --foreground --tag scr4x_deep_seed$s > $D/wrap_seed$s.log 2>&1
  echo "seed$s $(sed -n 's/^run dir : //p' $D/wrap_seed$s.log | head -1)" >> $D/runs.txt; }
export -f one; export T P D
S=${*:-$(seq 3001 3010)}
for s in $S; do [ -f $D/cat/val600_scr4x_deep_seed$s ] || { echo "seed $s" > $D/cat/val600_scr4x_deep_seed$s; sed 's/vistime 97700/vistime 390800/' $P/validation_stopD/cat/val600_seed1000 >> $D/cat/val600_scr4x_deep_seed$s; }; done
echo "$(date '+%F %T') START $(echo $S)" >> $D/progress.log
printf '%s\n' $S | xargs -P 3 -I{} bash -c 'one {}'
echo "$(date '+%F %T') DONE" >> $D/progress.log
