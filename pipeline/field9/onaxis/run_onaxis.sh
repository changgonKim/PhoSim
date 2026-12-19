#!/usr/bin/env bash
# On-axis (F5) runs unified to the field9 option-D setup: pupil1 300 mm, PM/SM/TM 260.2490818684/92.3969836618/
# 188.8203544688, Det 100, cmd/cmd_field9_stopD, structure.txt pupilscreen + stopD/pupilscreen.fits, 2100 x 20 um chip.
# Cases (same sigma_tot on PM/SM/TM): R0 0.116, R1 0.58, R2 1.16, R3 2.32, R4 5.79 nm (B 1 mm, C 1.3);
# W 1.00 nm (B 46 mm, C 3.1); S smooth (sigma 0). lambda 200 / 480 / 1000 nm. 480 nm R0-R3 reused from field9 F5.
# Single cases: seed 1000 (default) + seed 2001 (check). R0: 10 x 1e8 with seeds 2001-2010. vistime 1375000 = 1e8.
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
O=$F9/onaxis; L=$O/runs.txt
declare -A SIG=( [R0]=1.16e-10 [R1]=5.8e-10 [R2]=1.16e-09 [R3]=2.32e-09 [R4]=5.79e-09 [W]=1.0e-09 [S]=0.0 )
declare -A BB=( [W]=0.046 ); declare -A CC=( [W]=3.1 )
mkinst() { c=$1 l=$2 n=onaxis_${1}_$2; s=${SIG[$c]}; b=${BB[$c]:-0.001}; cc=${CC[$c]:-1.3}
  python3 $O/onaxis_make.py --field 5 --name $n --sigma-pm $s --sigma-sm $s --sigma-tm $s --B $b --C $cc --lam $l \
     --pix 20.0 --npix 2100 --radii 260.2490818684 92.3969836618 188.8203544688 100.0 --vistime 1375000 >> $O/make.log
  awk 'BEGIN{OFS="\t"} $1=="pupil1"{$5=300} {print}' $O/inst/$n/optics_0.txt > $O/inst/$n/o.tmp && mv $O/inst/$n/o.tmp $O/inst/$n/optics_0.txt
  echo "pupilscreen" > $O/inst/$n/structure.txt; cp $F9/stopD/pupilscreen.fits $O/inst/$n/; }
one() { inst=$1 k=$2; n=$inst${k:+_seed$k}
  grep -q "^$n " $L 2>/dev/null && return
  { [ -n "$k" ] && echo "seed $k"; cat $O/cat/$inst; } > $O/cat/$n.run
  tmp=$(mktemp -p $O .wrap_XXXX)
  $PIPE/run_phosim.sh $O/cat/$n.run -c $F9/cmd/cmd_field9_stopD -i $O/inst/$inst --phosim v6.3 --no-events --foreground --tag f9oa_$n > $tmp 2>&1
  echo "$n $(sed -n 's/^run dir : //p' $tmp | head -1) $O/inst/$inst" >> $L; rm -f $tmp
  echo "$(date '+%F %T') done $n exit $(cat $(tail -1 $L | awk '{print $2}')/exit_status)" >> $O/progress.log; }
export -f one; export F9 PIPE O L
echo "$(date '+%F %T') START" >> $O/progress.log
JOBS=$(mktemp)
for l in 480 200 1000; do for c in R0 R1 R2 R3 R4 W S; do
  [ $l = 480 ] && case $c in R0|R1|R2|R3) continue;; esac
  [ -d $O/inst/onaxis_${c}_$l ] || mkinst $c $l
  if [ $c = R0 ]; then for k in $(seq 2001 2010); do echo "onaxis_${c}_$l $k" >> $JOBS; done
  else echo "onaxis_${c}_$l" >> $JOBS; echo "onaxis_${c}_$l 2001" >> $JOBS; fi
done; done
wc -l < $JOBS >> $O/progress.log
xargs -P 3 -L 1 bash -c 'one "$0" "${1:-}"' < $JOBS; rm -f $JOBS
echo "$(date '+%F %T') ALLDONE" >> $O/progress.log
