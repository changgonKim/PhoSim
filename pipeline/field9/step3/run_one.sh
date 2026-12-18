#!/usr/bin/env bash
# One field9 Step-3 run with the option-D setup (SM = aperture stop):
#   pupil1 300 mm, PM 260.2490818684, SM 92.3969836618 (2023 design stop), TM 188.8203544688, Det 100 mm,
#   ipoly rescaled (cmd/cmd_field9_stopD), structure.txt "pupilscreen" + stopD/pupilscreen.fits (400 mm pupil
#   diffraction), 480 nm, diffractionmode 1, microroughness 1, same sigma/B/C on PM/SM/TM, 42 mm chip (2100 x 20 um).
# Usage: run_one.sh NAME FIELD SIGMA_m VISTIME LOGFILE [INSTNAME]
set -u
F9=/home/irlab/Desktop/changgon/phosim/pipeline/field9; PIPE=/home/irlab/Desktop/changgon/phosim/pipeline
n=$1 f=$2 s=$3 vt=$4 log=$5 inst=${6:-$1}
DR="260.2490818684 92.3969836618 188.8203544688 100.0"
if [ "$inst" = "$n" ] || [ ! -d $F9/inst/$inst ]; then
  python3 $F9/field9_make.py --field $f --name $inst --sigma $s --pix 20.0 --npix 2100 --radii $DR --vistime $vt >/dev/null
  awk 'BEGIN{OFS="\t"} $1=="pupil1"{$5=300} {print}' $F9/inst/$inst/optics_0.txt > $F9/inst/$inst/o.tmp && mv $F9/inst/$inst/o.tmp $F9/inst/$inst/optics_0.txt
  echo "pupilscreen" > $F9/inst/$inst/structure.txt; cp $F9/stopD/pupilscreen.fits $F9/inst/$inst/
fi
tmp=$(mktemp -p $F9/step3 .wrap_XXXX)
$PIPE/run_phosim.sh $F9/cat/$inst -c $F9/cmd/cmd_field9_stopD -i $F9/inst/$inst --phosim v6.3 --no-events --foreground --tag f9_$n > $tmp 2>&1
rd=$(sed -n 's/^run dir : //p' $tmp | head -1); rm -f $tmp
echo "$n $rd $F9/inst/$inst" >> $log
