#!/usr/bin/env bash
# Option-D diagnostics at F1: which mirror clips the remaining ~5%?  (PM 320 / TM 240, and PM 320 only)
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
LOG=$F9/stopD/runs.txt
run() { local n=$1 f=$2 r=$3 c=$4
  python3 $F9/field9_make.py --field $f --name $n --sigma 0.0 --pix 20.0 --npix 2100 --radii $r --vistime 275000 >/dev/null
  awk 'BEGIN{OFS="\t"} $1=="pupil1"{$5=300} {print}' $F9/inst/$n/optics_0.txt > $F9/inst/$n/o.tmp && mv $F9/inst/$n/o.tmp $F9/inst/$n/optics_0.txt
  echo "pupilscreen" > $F9/inst/$n/structure.txt; cp $F9/stopD/pupilscreen.fits $F9/inst/$n/
  $PIPE/run_phosim.sh $F9/cat/$n -c $F9/cmd/$c -i $F9/inst/$n --phosim v6.3 --no-events --foreground --tag f9_$n >/dev/null 2>&1
  echo "$n $(readlink -f /home/irlab/Desktop/changgon/phosim/runs/latest)" >> $LOG
}
run Ddiag_huge_big_F1 1 "320 92.3969836618 240 100.0" cmd_diag_stopD_huge
run Ddiag_PM_big_F1 1 "320 92.3969836618 188.8203544688 100.0" cmd_diag_stopD_PM
echo DIAGDONE >> $LOG
