#!/usr/bin/env bash
# Step 3: 9 fields x 4 sigma, option-D setup (see run_one.sh). Launched photons: 1e8 (vistime 1.375e6) for
# sigma 2.32/1.16/0.58 nm, 1e9 (vistime 1.375e7) for 0.116 nm (2.75e5 -> 2.00e7 launched with pupil1 300 mm).
# Usage: run_step3.sh NPARALLEL.  Jobs ordered longest first; finished runs are logged in step3/runs.txt.
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; L=$F9/step3/runs.txt; touch $L
NP=${1:-1}
jobs=$F9/step3/jobs.txt; : > $jobs
for f in 1 2 3 4 5 6 7 8 9; do echo "F${f}_s0p116 $f 1.16e-10 13750000" >> $jobs; done
for s in "2p32 2.32e-9" "1p16 1.16e-9" "0p58 5.8e-10"; do set -- $s
  for f in 1 2 3 4 5 6 7 8 9; do echo "F${f}_s$1 $f $2 1375000" >> $jobs; done; done
# skip jobs already done (restartable)
grep -v -F -f <(awk '{print $1" "}' $L) $jobs > $jobs.todo || true
echo "$(date '+%F %T') start: $(wc -l < $jobs.todo) jobs, $NP parallel" >> $F9/step3/progress.log
xargs -P $NP -L 1 sh -c '"$0"/run_one.sh "$1" "$2" "$3" "$4" '"$L"'; echo "$(date "+%F %T") done $1" >> "$0"/progress.log' $F9/step3 < $jobs.todo
echo "$(date '+%F %T') ALLDONE" >> $F9/step3/progress.log
