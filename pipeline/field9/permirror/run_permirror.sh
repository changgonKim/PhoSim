#!/usr/bin/env bash
# Per-mirror microroughness runs, F5, option-D setup (same as field9 step3/run_one.sh):
#   pupil1 300 mm, PM/SM/TM 260.2490818684/92.3969836618/188.8203544688, Det 100, cmd/cmd_field9_stopD,
#   structure.txt "pupilscreen" + stopD/pupilscreen.fits, diffractionmode 1, microroughness 1, B 1 mm, C 1.3,
#   2100 x 20 um chip. sigma_tot 1.158e-9 m on ONE mirror, the other two sigma 0.
#   lambda 200 / 480 / 1000 nm. vistime 1375000 (9.99e7 launched). 3 in parallel.
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
P=$F9/permirror; L=$P/runs.txt; S=1.158e-9
one() { m=$1 lam=$2; n=permirror_${m}_${lam}
  grep -q "^$n " $L 2>/dev/null && return
  case $m in PM) s="$S 0.0 0.0";; SM) s="0.0 $S 0.0";; TM) s="0.0 0.0 $S";; esac
  set -- $s
  python3 $P/permirror_make.py --field 5 --name $n --sigma-pm $1 --sigma-sm $2 --sigma-tm $3 --lam $lam \
     --pix 20.0 --npix 2100 --radii 260.2490818684 92.3969836618 188.8203544688 100.0 --vistime 1375000 > $P/inst_$n.log
  awk 'BEGIN{OFS="\t"} $1=="pupil1"{$5=300} {print}' $P/inst/$n/optics_0.txt > $P/inst/$n/o.tmp && mv $P/inst/$n/o.tmp $P/inst/$n/optics_0.txt
  echo "pupilscreen" > $P/inst/$n/structure.txt; cp $F9/stopD/pupilscreen.fits $P/inst/$n/
  tmp=$(mktemp -p $P .wrap_XXXX)
  $PIPE/run_phosim.sh $P/cat/$n -c $F9/cmd/cmd_field9_stopD -i $P/inst/$n --phosim v6.3 --no-events --foreground --tag f9pm_$n > $tmp 2>&1
  echo "$n $(sed -n 's/^run dir : //p' $tmp | head -1) $P/inst/$n" >> $L; rm -f $tmp
  echo "$(date '+%F %T') done $n" >> $P/progress.log
}
export -f one; export F9 PIPE P L S
echo "$(date '+%F %T') START" >> $P/progress.log
for lam in 480 200 1000; do for m in PM SM TM; do echo "$m $lam"; done; done | xargs -P 3 -L 1 bash -c 'one "$0" "$1"'
echo "$(date '+%F %T') ALLDONE" >> $P/progress.log
