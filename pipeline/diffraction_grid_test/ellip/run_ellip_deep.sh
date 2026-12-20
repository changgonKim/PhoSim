#!/usr/bin/env bash
# Deep 600 nm on-axis option-D run with the elliptical 4x pupil screen (417.0 x 390.7 mm, measured entrance pupil).
# Same as ../deep/run_deep.sh except the instrument: inst/F5_600_smooth_scr4x_ellip = copy of ../inst/F5_600_smooth_scr4x
# with pupilscreen.fits replaced by pupilscreen_x4_ellip.fits. Catalogs ../deep/cat/val600_scr4x_deep_seed<k>
# (vistime 390800 -> 2.84e7 launched). Seeds 3001-3010, 3 in parallel. Usage: run_ellip_deep.sh [seed ...]
T=/home/irlab/Desktop/changgon/phosim/pipeline/diffraction_grid_test; P=/home/irlab/Desktop/changgon/phosim/pipeline; E=$T/ellip
I=$E/inst/F5_600_smooth_scr4x_ellip
if [ ! -d $I ]; then mkdir -p $E/inst; cp -r $T/inst/F5_600_smooth_scr4x $I; cp $E/pupilscreen_x4_ellip.fits $I/pupilscreen.fits; fi
one() { s=$1; $P/run_phosim.sh $T/deep/cat/val600_scr4x_deep_seed$s -c $P/field9/cmd/cmd_field9_stopD -i $I \
    --phosim v6.3 --no-events --foreground --tag scr4x_ellip_deep_seed$s > $E/wrap_seed$s.log 2>&1
  echo "seed$s $(sed -n 's/^run dir : //p' $E/wrap_seed$s.log | head -1)" >> $E/runs.txt; }
export -f one; export T P E I
S=${*:-$(seq 3001 3010)}
echo "$(date '+%F %T') START $(echo $S)" >> $E/progress.log
printf '%s\n' $S | xargs -P 3 -I{} bash -c 'one {}'
echo "$(date '+%F %T') DONE" >> $E/progress.log
