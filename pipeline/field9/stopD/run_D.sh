#!/usr/bin/env bash
# Option D checks: SM = hard aperture stop (design 92.39698 mm), pupil1 enlarged to 300 mm,
# PM/TM design apertures; diffraction kept at 400 mm pupil via pupilscreen.fits. sigma 0, vistime 2.75e5.
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
DR="260.2490818684 92.3969836618 188.8203544688 100.0"
OLDR="211.231730533365 94.6409226276508 133.872076041151 49.716004469370567"
LOG=$F9/stopD/runs.txt; : > $LOG
run() { # name field radii cmd pix npix pupilR pupilscreen(0/1)
  local n=$1 f=$2 r=$3 c=$4 p=$5 np=$6 pr=$7 ps=$8
  python3 $F9/field9_make.py --field $f --name $n --sigma 0.0 --pix $p --npix $np --radii $r --vistime 275000 >/dev/null
  awk -v pr=$pr 'BEGIN{OFS="\t"} $1=="pupil1"{$5=pr} {print}' $F9/inst/$n/optics_0.txt > $F9/inst/$n/o.tmp && mv $F9/inst/$n/o.tmp $F9/inst/$n/optics_0.txt
  if [ $ps = 1 ]; then echo "pupilscreen" > $F9/inst/$n/structure.txt; cp $F9/stopD/pupilscreen.fits $F9/inst/$n/; fi
  $PIPE/run_phosim.sh $F9/cat/$n -c $F9/cmd/$c -i $F9/inst/$n --phosim v6.3 --no-events --foreground --tag f9_$n >/dev/null 2>&1
  echo "$n $(readlink -f /home/irlab/Desktop/changgon/phosim/runs/latest)" >> $LOG
}
run ps200_old_fine_F5 5 "$OLDR" cmd_field9_origR 0.193671875 1024 200 1
run Dnops_fine_F5 5 "$DR" cmd_field9_stopD 0.193671875 1024 300 0
for f in 5 1 2 3 4 6 7 8 9; do run D_fine_F$f $f "$DR" cmd_field9_stopD 0.193671875 1024 300 1; done
for f in 5 1 2 3 4 6 7 8 9; do run D_big_F$f $f "$DR" cmd_field9_stopD 20.0 2100 300 1; done
echo DONE >> $LOG
