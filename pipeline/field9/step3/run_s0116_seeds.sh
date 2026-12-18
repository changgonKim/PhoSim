#!/usr/bin/env bash
# sigma 0.116 nm replacement: single 1e9-photon runs lost ~80% of the scattering in 5 of 9 fields (PhoSim
# long-run artefact; 1e8 runs are correct), so each field is run as 10 x 1e8 launched (vistime 1.375e6) with
# catalog seeds 2001..2010 and summed afterwards. Same instrument dirs (inst/F<f>_s0p116), option-D setup.
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
L=$F9/step3/runs_s0116_seeds.txt; touch $L; mkdir -p $F9/cat/seeds
one() { f=$1 k=$2; n=F${f}_s0p116_seed$k
  grep -q "^$n " $L && return
  sed -e "s/^vistime .*/vistime 1375000/" $F9/cat/F${f}_s0p116 | sed "1i seed $k" > $F9/cat/seeds/$n
  tmp=$(mktemp -p $F9/step3 .wrap_XXXX)
  $PIPE/run_phosim.sh $F9/cat/seeds/$n -c $F9/cmd/cmd_field9_stopD -i $F9/inst/F${f}_s0p116 --phosim v6.3 --no-events --foreground --tag f9_$n > $tmp 2>&1
  echo "$n $(sed -n 's/^run dir : //p' $tmp | head -1) $F9/inst/F${f}_s0p116" >> $L; rm -f $tmp
  echo "$(date '+%F %T') done $n" >> $F9/step3/progress_seeds.log
}
export -f one; export F9 PIPE L
for f in 1 2 3 4 5 6 7 8 9; do for k in $(seq 2001 2010); do echo "$f $k"; done; done | xargs -P 3 -L 1 bash -c 'one "$0" "$1"'
echo "$(date '+%F %T') ALLDONE" >> $F9/step3/progress_seeds.log
