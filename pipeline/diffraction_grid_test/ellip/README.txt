ellip/: diffraction with the measured elliptical entrance pupil (option D, 600 nm, on-axis, 4x screen)
=====================================================================================================
Date: 2026-12-20. PhoSim v6.3.1 (stock, 9aa8767). Nothing in the PhoSim source, original instruments or command files changed.

1. ENTRANCE-PUPIL FOOTPRINT (pupil_footprint.py; pupil_footprint.txt/.json)
Run:
- 600 nm on-axis option D (instrument ../inst/F5_600_smooth_scr4x, cmd_field9_stopD), event file on.
- 9.98e6 launched, seed 3101, catalog cat/fp600_1e7; runs_fp.txt.
- Only the 3,516,548 photons that reach the detector are used (those that pass the SM stop and the other mirrors).
- Their hit points in the pupil1 plane (z = 0, global x/y) are measured.
- The 1.6 GB event file stays in the run folder (not committed).
Results:
- full width X 416.79 mm (x -208.40 .. +208.39); full width Y 390.67 mm (y -200.81 .. +189.86)
- centroid (0.04, -5.83) mm: the beam is decentred 5.8 mm in -Y (no effect on the diffraction pattern shape)
- moment ellipse (uniform fill): 417.04 x 390.74 mm, axes along X/Y (tilt 0.1 deg); area 127,984 mm^2
- convex-hull area 127,954 mm^2 (equal-area circle 403.6 mm)
- ellipse fitted to the outermost points in 360 azimuth bins: 417.00 x 390.65 mm, axis tilt 0.0 deg.
  Boundary residual rms 0.32 mm, max 0.78 mm.
- The shape is an ellipse within the measurement (ray sampling). Axis ratio X/Y = 1.0675.
- Earlier 480 nm footprint (field9/onaxis/footprint, 35k rays): 416.0 x 389.7 mm. Consistent.

2. ELLIPTICAL SCREEN (make_pupilscreen_ellip.py -> pupilscreen_x4_ellip.fits, _mask.npy)
- Same convention as the 4x circular screen: 512^2, pixel 6.25 mm (400 mm / 64), PADDING 32, PSCALE 102.4, and the
  same row-stride correction (the emulated 512^2 screen equals the mask exactly).
- Ellipse 417.0 x 390.7 mm = 66.7 x 62.5 pixels, hard edge. Lit width 66 x 62 pixels = 412.5 x 387.5 mm.
- Axes: PhoSim transposes the screen (photonmanipulate.cpp:1496), and kick x comes from the first FFT index
  (:122-127). So kick X is conjugate to the mask's column index, and the mask is built as M[y, x].
  An offline emulation confirms the X rings move in and the Y rings stay.
- Instrument inst/F5_600_smooth_scr4x_ellip: copy of ../inst/F5_600_smooth_scr4x with only pupilscreen.fits
  replaced.

3. DEEP RUN (run_ellip_deep.sh; runs.txt, progress.log, wrap_seed*.log)
- Same as ../deep: catalogs ../deep/cat/val600_scr4x_deep_seed3001-3010 (2.84e7 launched each).
- 3 in parallel, 13:47:07 - 13:51:28 (4 min 21 s), 56-67 s each, all exit 0.
- Checks (ellip_sum.py; ellip_check.csv):
  - det/launched 0.35202-0.35231;
  - centroid x 511.463-511.484, y 510.014-510.026;
  - peak/detected 6.166e-3 - 6.218e-3;
  - FWHM/EE within 1% of the median.
  - Nothing flagged, nothing rerun.
- Sum: ../../validation_stopD/phosim_psf_600nm_scr4x_ellip_deep.fits.gz (int32 electrons; 2.84e8 launched,
  1.0002e8 detected; header of the seed-3001 run plus NSUM/SEEDS/LAUNCHED/DETECTED/HISTORY).

4. METRICS (psfmetrics.py; ellip_metrics.txt). Both centroids round to pixel 511, so the FWHM values compare directly
(see ../deep/README.txt about this).
                  scr4x_deep (circle 400 mm)   scr4x_ellip_deep (417.0 x 390.7 mm)
FWHM X [um]       2.0029                       1.9391   (-3.2%)
FWHM Y [um]       2.3409                       2.3843   (+1.9%)
EE50 [um]         1.2006                       1.1941
EE80 [um]         2.1949                       2.1924
EE90 [um]         3.7141                       3.6995
peak/detected     6.095e-3                     6.191e-3
Run-to-run std (ellip, 1e7 detected each): FWHM X 0.0045, FWHM Y 0.0087, EE50 0.0030, EE80 0.0005, EE90 0.0038 um.

Ring maxima along X and Y through the centroid (ring_spacing.py; ring_spacing.txt/.json, ring_spacing_fit2to10.txt)
- Method: cuts interpolated to the centroid row/column; log intensity flattened by a smooth trend; peaks with
  separation >= 1.16 um and prominence >= 0.03 dex; first 10 per side.
- Ring 1 is excluded from the spacing fit: on the Y cut it is a shoulder of the broad core.
- Mean spacing = slope of position vs ring number, rings 2-10, average of the + and - sides.
                  spacing X    spacing Y    Y/X
circle (400 mm)   1.784 um     1.779 um     0.997
ellipse           1.743 um     1.855 um     1.064
Zemax (yours)     1.71         1.83         1.07
Expected lambda*f/D (f = 1200.0 mm, 600 nm):
- circle 1.800;
- ellipse 1.727 (X) / 1.843 (Y);
- for the lit staircase widths (412.5 / 387.5 mm): 1.745 / 1.858. These match the PhoSim values.
Ring positions (mean of both sides, um):
  circle  X: 3.17 4.94 6.69 8.60 10.34 12.07 13.85 15.70 17.53 19.15
  circle  Y: 2.41 4.91 6.69 8.60 10.27 12.14 13.79 15.69 17.39 19.15
  ellipse X: 3.08 4.75 6.42 8.20 10.02 11.71 13.41 15.17 17.05 18.60
  ellipse Y: 2.32 5.00 6.92 8.73 10.59 12.49 14.34 16.11 17.89 19.97

Notes
- The elliptical screen gives the X/Y ring-spacing ratio of Zemax (1.064 vs 1.07).
- The remaining ~2% gap in absolute spacing (1.743 vs 1.71, 1.855 vs 1.83) comes from the hard-edged 6.25 mm
  pixels. The lit pupil is 412.5 x 387.5 mm instead of 417.0 x 390.7. Options to close it:
  - make the ellipse one pixel wider in the screen;
  - use an anti-aliased (grey) edge;
  - use a finer pixel. A finer pixel raises the kick step above the 0.19 um detector pixel (see ../REPORT.txt).
- The Y cut is not symmetric (+ and - sides differ by up to 0.4 um) because the design is not symmetric in Y.
