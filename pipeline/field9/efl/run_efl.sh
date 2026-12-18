#!/usr/bin/env bash
# EFL check: option-D setup, sigma 0, fine chip (0.193671875 um x 1024), stars at (+-0.1, 0) and (0, +-0.1) deg.
# Chip placed at the predicted position (f = 1200.2 mm) + the F5 offset; centroid gives the exact image position.
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
L=$F9/efl/runs.txt; : > $L
DR="260.2490818684 92.3969836618 188.8203544688 100.0"
for spec in "efl_xp 0.1 0" "efl_xm -0.1 0" "efl_yp 0 0.1" "efl_ym 0 -0.1"; do
  set -- $spec; n=$1 X=$2 Y=$3
  ab=$(python3 -c "import math;f=1200.2;print(-0.00015871651770590824-f*math.tan(math.radians($X)), 0.0006231494249015453-f*math.tan(math.radians($Y)))")
  python3 $F9/field9_make.py --field 5 --xy $X $Y --ab $ab --name $n --sigma 0.0 --pix 0.193671875 --npix 1024 --radii $DR --vistime 275000 >/dev/null
  awk 'BEGIN{OFS="\t"} $1=="pupil1"{$5=300} {print}' $F9/inst/$n/optics_0.txt > $F9/inst/$n/o.tmp && mv $F9/inst/$n/o.tmp $F9/inst/$n/optics_0.txt
  echo "pupilscreen" > $F9/inst/$n/structure.txt; cp $F9/stopD/pupilscreen.fits $F9/inst/$n/
  tmp=$(mktemp -p $F9/efl .wrap_XXXX)
  $PIPE/run_phosim.sh $F9/cat/$n -c $F9/cmd/cmd_field9_stopD -i $F9/inst/$n --phosim v6.3 --no-events --foreground --tag f9_$n > $tmp 2>&1
  echo "$n $(sed -n 's/^run dir : //p' $tmp | head -1) $F9/inst/$n" >> $L; rm -f $tmp
done
echo DONE >> $L
