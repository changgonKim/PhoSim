#!/usr/bin/env bash
# 600 nm on-axis smooth option-D runs with 2x and 4x finer pupil screens. Same catalog as validation_stopD
# (cat/val600_seed1000: vistime 97700 -> 7.10e6 launched, default seed 1000), same command file (field9 cmd_field9_stopD,
# eventfile 0). Instruments: copies of validation_stopD/inst/F5_600_smooth with pupilscreen.fits replaced.
T=/home/irlab/Desktop/changgon/phosim/pipeline/diffraction_grid_test; V=/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD
P=/home/irlab/Desktop/changgon/phosim/pipeline
rm -f $T/runs.txt; mkdir -p $T/inst
one() { f=$1; d=$T/inst/F5_600_smooth_scr${f}x; rm -rf $d; cp -r $V/inst/F5_600_smooth $d; cp $T/screens/pupilscreen_x$f.fits $d/pupilscreen.fits
  $P/run_phosim.sh $V/cat/val600_seed1000 -c $P/field9/cmd/cmd_field9_stopD -i $d --phosim v6.3 --no-events --foreground --tag val600_scr${f}x > $T/wrap_scr${f}x.log 2>&1
  echo "scr${f}x $(sed -n 's/^run dir : //p' $T/wrap_scr${f}x.log | head -1)" >> $T/runs.txt; }
one 2 & one 4 & wait
