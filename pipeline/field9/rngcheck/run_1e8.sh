#!/usr/bin/env bash
# Rerun sigma 0.116 nm at 1e8 launched (vistime 1.375e6) for F4 (bad at 1e9) and F5 (good at 1e9), in parallel.
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; L=$F9/rngcheck/runs.txt; : > $L
$F9/step3/run_one.sh F4_s0p116_1e8 4 1.16e-10 1375000 $L &
$F9/step3/run_one.sh F5_s0p116_1e8 5 1.16e-10 1375000 $L &
$F9/step3/run_one.sh F7_s0p116_1e8 7 1.16e-10 1375000 $L &
wait; echo DONE >> $L
