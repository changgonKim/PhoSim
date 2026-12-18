#!/usr/bin/env bash
# Step-2 checks: sigma=0, 1e7 photons (vistime 2.75e5), 480 nm, v6.3.1
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9
PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
PY=python3
NEWR="260.2490818684 94.6409226276508 188.8203544688 100.0"
OLDR="211.231730533365 94.6409226276508 133.872076041151 49.716004469370567"
LOG=$F9/check/runs.txt; : > $LOG
run() { # name field radii cmd pix npix
  local n=$1 f=$2 r=$3 c=$4 p=$5 np=$6
  $PY $F9/field9_make.py --field $f --name $n --sigma 0.0 --pix $p --npix $np --radii $r --vistime 275000 >/dev/null
  $PIPE/run_phosim.sh $F9/cat/$n -c $F9/cmd/$c -i $F9/inst/$n --phosim v6.3 --no-events --foreground --tag f9_$n >/dev/null 2>&1
  echo "$n $(readlink -f /home/irlab/Desktop/changgon/phosim/runs/latest)" >> $LOG
}
run chk_old_fine_F5 5 "$OLDR" cmd_field9_origR 0.193671875 1024
for f in 1 2 3 4 5 6 7 8 9; do run chk_new_fine_F$f $f "$NEWR" cmd_field9_bigR 0.193671875 1024; done
for f in 1 2 3 4 5 6 7 8 9; do run chk_new_big_F$f $f "$NEWR" cmd_field9_bigR 20.0 2100; done
for f in 1 2 3 4 5 6 7 8 9; do run chk_old_big_F$f $f "$OLDR" cmd_field9_origR 20.0 2100; done
echo DONE >> $LOG
