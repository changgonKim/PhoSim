#!/usr/bin/env bash
# PhoSim-vs-Zemax core validation, option-D setup, 600 nm. New copies only.
# Instrument inst/F5_600_smooth: copy of pipeline/field9/inst/F5_s1p16 (option D: pupil1 300 mm, PM/SM/TM 260.2490818684/
# 92.3969836618/188.8203544688, Det 100, structure.txt pupilscreen + 400 mm pupilscreen.fits, F5 image-surface slide), with
#  - optics band 0.599-0.601 um (centre 0.600)
#  - rough_PM/SM/TM.txt sigma 0 (no roughness scattering)
#  - one 1024 x 1024 chip of 0.193671875 um pixels at (0,0) (as the old 9-field 600 nm runs, make_field.py).
# Catalog: one g = 20 star on axis (RA 0, Dec 0), ../sky/sed_mono600.txt; vistime set by run_val.sh.
V=/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD; SRC=/home/irlab/Desktop/changgon/phosim/pipeline/field9/inst/F5_s1p16
D=$V/inst/F5_600_smooth; rm -rf $D; mkdir -p $V/inst; cp -r $SRC $D; rm -f $D/field9_meta.json
awk 'NR==1{$3="0.599";$4="0.601";$5="0.6"} {print}' $SRC/optics_0.txt > $D/optics_0.txt
for m in PM SM TM; do printf '# scattering-only coating file (no reflectance table -> throughput unchanged)\n# scattering sigma[m, per-mirror total rms] B[m] C\nscattering 0.0 0.001 1.3\n' > $D/rough_$m.txt; done
Z=$(printf '0.0 %.0s' $(seq 21))
{ grep '^#' $SRC/focalplanelayout.txt; printf 'chip\t0.0 0.0\t0.193671875 1024 1024 silicon CCD frame 0.1 0.1\tGroup0 0.0 0.0 0.0 0.0 0.0 0.0 zern %s\n' "${Z% }"; } > $D/focalplanelayout.txt
{ grep '^#' $SRC/segmentation.txt; printf 'chip\t   1\t     1024        1024 0 0 0 0 0 0\n'
  printf 'chip_amplifier\t0    1023   0    1023 0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0 0 0 0 0 0 0\n'; } > $D/segmentation.txt
diff <(sed 1d $SRC/optics_0.txt) <(sed 1d $D/optics_0.txt) && head -1 $D/optics_0.txt
