pipeline/validation_stopD: PhoSim PSF core at 600 nm with the option-D setup (for the Zemax comparison)
=======================================================================================================

Date: 2026-12-20. PhoSim v6.3.1 (stock, 9aa8767). The Zemax Huygens PSF and the comparison are done elsewhere;
this folder holds only the PhoSim side.

FILES
phosim_psf_600nm.fits.gz         PhoSim electron image, default seed 1000
phosim_psf_600nm_seed2.fits.gz   the same with seed 2001
    1024 x 1024 pixels of 0.193671875 um (198.3 x 198.3 um), the same chip as the old 9-field 600 nm runs.
metrics_600nm.csv / .json        psfmetrics.py results for both images and for the old-setup F5 images (A and B')
make_val.sh (instrument), run_val.sh (runs), measure_val.py (metrics + FITS copies), runs.txt (run folders),
cat/ (catalogs), inst/F5_600_smooth/ (instrument).

SETUP
- Command file pipeline/field9/cmd/cmd_field9_stopD, run with eventfile 0 (option D: SM aperture stop, pupil1 300 mm,
  2023 presentation radii PM 260.2490818684 / SM 92.3969836618 / TM 188.8203544688 mm, Det 100 mm, ipoly rescaled,
  400 mm pupilscreen for the diffraction kick, diffractionmode 1). Atmosphere, background, detector, coating and
  contamination off.
- Instrument inst/F5_600_smooth: copy of pipeline/field9/inst/F5_s1p16 (F5 image-surface slide), with optics band
  0.599-0.601 um, rough_PM/SM/TM.txt sigma 0 (no roughness scattering; microroughness 1 in the command file but zero
  sigma gives no kick), and one 1024 x 1024 chip of 0.193671875 um pixels at (0,0).
- Catalog: one g = 20 star on axis (RA 0, Dec 0), monochromatic 600 nm SED (sed_mono600), vistime 97700
  -> 7.10e6 launched photons, 2.50e6 detected (det/launched 0.352).
- The star falls at pixel (511.48, 510.02); the chip centre is (511.5, 511.5): offset -0.00, -0.29 um.
- Run time: 23 s each (both seeds in parallel). A 1e6-photon test (10 s) was used to set vistime.

METRICS (pipeline/psfmetrics.py: centroid within 60 px of the peak, X/Y cuts through the centroid pixel, FWHM by
linear interpolation, EE radii about the centroid normalised to the total flux in the image)
                     FWHM X    FWHM Y    EE50      EE80      EE90      peak    total
option D, seed 1000  1.904 um  2.293 um  1.195 um  2.170 um  3.609 um  16300   2.500e6
option D, seed 2001  1.934     2.284     1.191     2.166     3.593     16106   2.499e6
old A, F5            1.574     1.896     1.150     2.213     4.230     20803   2.546e6
old B', F5           1.576     1.891     1.140     2.204     4.232     20646   2.516e6
Ideal Airy, f/3.0, 600 nm: FWHM 1.852 um, EE50 0.963 um, EE80 1.614 um, EE90 3.421 um (radii).
In pixels (0.193671875 um): option D seed 1000 FWHM 9.83 / 11.84, EE50 6.17, EE80 11.20, EE90 18.63.

The old values in REPORT_9field_600nm.txt (A, F5: FWHM 9.23 px = 1.787 um, EE50 5.74 px = 1.111 um, EE80 11.47 px
= 2.222 um) came from the 9-field measuring code (a single FWHM, EE about a different centre); the table above
re-measures the same old images with psfmetrics.py so that all rows use one code.

NOTES
- Seed check: the two option-D seeds agree within 1.6% (FWHM X) and 0.5% (all other metrics).
- Option D has a broader core than the old setup (FWHM +21% in both X and Y, peak -22%) but less light far out
  (EE90 3.61 vs 4.23 um). Its FWHM X (1.90 um) is close to the ideal Airy value (1.85 um); the old-setup FWHM was
  below the Airy value. Option D takes its diffraction kick from the 400 mm pupilscreen; the old setups had no
  pupilscreen and ran on an older PhoSim build, so the difference probably comes from the diffraction aperture
  (not investigated further).
- Old A: original radii (PM 211.23, SM 94.64, TM 133.87, Det 49.716 mm); old B': presentation radii without the
  pupilscreen; both run with PhoSim messier-work-2023 (7a3f37d2), sed_flat, band 0.599-0.601 um.
