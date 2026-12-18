#!/usr/bin/env bash
# Parallel test: same run (F1, sigma 2.32 nm, 2e7 photons) once serial, then twice in parallel.
# Seed is fixed (1000), so images must be identical; compares wall times.
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; L=$F9/step3/ptest_runs.txt; : > $L
cd $F9/step3
./run_one.sh ptest_serial 1 2.32e-9 275000 $L ptest_F1
./run_one.sh ptest_par1 1 2.32e-9 275000 $L ptest_F1 &
sleep 2
./run_one.sh ptest_par2 1 2.32e-9 275000 $L ptest_F1 &
wait
echo DONE >> $L
