#!/usr/bin/env bash
# Two 600 nm option-D runs (vistime 97700 -> 7.1e6 launched, ~2.5e6 detected): default seed 1000 and seed 2001.
V=/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD; P=/home/irlab/Desktop/changgon/phosim/pipeline
one() { $P/run_phosim.sh $V/cat/val600_$1 -c $P/field9/cmd/cmd_field9_stopD -i $V/inst/F5_600_smooth --phosim v6.3 --no-events --foreground --tag val600_$1 > $V/wrap_$1.log 2>&1
  echo "val600_$1 $(sed -n 's/^run dir : //p' $V/wrap_$1.log | head -1)" >> $V/runs.txt; }
rm -f $V/runs.txt; one seed1000 & one seed2001 & wait
