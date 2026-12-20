deep/: deep 600 nm on-axis option-D run with the 4x pupil screen (for the Zemax PSF comparison)
=============================================================================================
Date: 2026-12-20. PhoSim v6.3.1 (stock, 9aa8767). Nothing in the PhoSim source, original instruments or command files changed.

Setup: identical to ../../validation_stopD/phosim_psf_600nm_scr4x.fits.gz.
- Instrument ../inst/F5_600_smooth_scr4x, used as is: a copy of validation_stopD/inst/F5_600_smooth with
  screens/pupilscreen_x4.fits.
- Command file pipeline/field9/cmd/cmd_field9_stopD, eventfile 0.
- Option D, 600 nm (band 0.599-0.601 um, sed_mono600), sigma 0 on all mirrors.
- Atmosphere, detector, coating and background off.
- 1024 x 1024 chip of 0.193671875 um pixels.
- Catalogs cat/val600_scr4x_deep_seed<k>: one g = 20 star on axis, vistime 390800 (2.84e7 launched), "seed <k>" line.

Runs (run_deep.sh; runs.txt, progress.log, wrap_seed*.log)
- 10 runs, seeds 3001-3010, 3 in parallel, 2026-12-20 13:22:20 - 13:26:39 (4 min 19 s), 57-68 s each, all exit 0.
- No single run above 1e8 photons.

Checks (deep_sum.py; deep_check.csv). Each run is compared with the median of the 10 and with the existing scr4x run.
- det/launched 0.35202-0.35231 (existing 0.35213).
- peak/detected 6.070e-3 - 6.133e-3 (existing 6.101e-3).
- centroid x 511.465-511.484, y 510.015-510.023 (existing 511.516, 510.018).
- FWHM and EE within 1% of the median.
- No run flagged; nothing rerun (no rejected.txt).

Sum: ../../validation_stopD/phosim_psf_600nm_scr4x_deep.fits.gz (int32 electrons per pixel).
- 2.84e8 launched, 1.0003e8 detected.
- Header of the seed-3001 run, plus NSUM, SEEDS, LAUNCHED, DETECTED and HISTORY.

Metrics (pipeline/psfmetrics.py; deep_metrics.txt)
                  scr4x (2.5e6 det)   scr4x_deep (1.0e8 det)
FWHM X [um]       2.0797              2.0029
FWHM Y [um]       2.3595              2.3409
EE50 [um]         1.2029              1.2006
EE80 [um]         2.1962              2.1949
EE90 [um]         3.7244              3.7141
peak/detected     6.101e-3            6.095e-3
centroid [px]     511.516, 510.018    511.468, 510.020
Run-to-run std of the 10 runs (1e7 detected each): FWHM X 0.0036, FWHM Y 0.0094, EE50 0.0019, EE80 0.0007,
EE90 0.0035 um.

Note on FWHM X:
- psfmetrics.py normalises the X and Y cuts to the pixel at round(centroid), not to the true peak. The centroid
  here lies almost exactly between pixels 511 and 512 (x = 511.47-511.52).
- The existing scr4x run (cx 511.516) used pixel 512; the deep sum (cx 511.468) used 511.
- Measured on the same pixel, the two agree within 0.015 um:
  - pixel 511: 2.0173 (scr4x) vs 2.0029 (deep);
  - pixel 512: 2.0797 vs 2.0646.
- So the FWHM X values carry a systematic of about +-0.03 um (3%) from the choice of pixel, much larger than the
  photon noise.
- The same effect is in the 1x vs 4x comparison in ../REPORT.txt: the 1x run used pixel 511. On the same pixel, the
  4x screen widens FWHM X by about 5% (1.904 -> 2.003 um), not 9%.
- EE values do not have this problem.
