pipeline/ngc5907_phosim: NGC 5907 as observed by MESSIER, PhoSim, five microroughness cases
===========================================================================================

Date: 2026-12-19. PhoSim v6.3.1 (stock, 9aa8767). Branch ngc5907-phosim (based on messier-field9-results,
whose pipeline/field9/cmd/cmd_field9_stopD, pipeline/field9/inst/F5_s1p16 and pipeline/run_phosim.sh are used).


PRODUCTS
fits/ngc5907_<case>.fits.gz, case = smooth, s0p1, s0p5, s1p0, s2p0
    Sum of 23 PhoSim sub-runs of 1e8 launched photons each (2.3e9 per case), float32, electrons per pixel.
    One chip of 2094 x 1571 pixels of 20 um = 3.4378"/pixel (2.000 x 1.500 deg); x is along RA (long field axis).
    Header: CASE, SIGBAND (nm, 1-500/mm), SIGTOT (nm, given to PhoSim), ROUGH_B, ROUGH_C, LAMBDA, LAUNCHED, NSUB, SEEDS,
    CPUSEC (sum of sub-run wall times), PIXSCALE, PIXSIZE, PHOSIM, and a TAN WCS (CD matrix).
    The WCS is fitted to Gaia DR3 stars in a PhoSim test image (rms 0.35 px). The image parity is flipped
    (det CD > 0): RA decreases with x as usual, but Dec decreases with y (north is down when shown origin-lower).
    Detected photons per case: 8.10e8 (det/launched 0.352).
figs/quicklook_ngc5907.png: the five images and s2p0 - smooth (4x4 binned, asinh stretch).
scene/: the PhoSim input scene (see SCENE).
inst/ngc_<case>/: the five PhoSim instrument folders.
cat/: two catalogs as examples (the 1e6 and 1e7 test runs). The 120 sub-run catalogs (about 1.1 MB each,
    137 MB in total) are not included; make_ngc.py cat 1e8 <seed> remakes any of them exactly.
seedcheck_excess.csv: the seed check used (see SEED CHECKS). seedcheck.csv: the first, insensitive check.
runs.txt (all 120 sub-runs, with run folders), rejected.txt (the 5 replaced sub-runs), progress.log (timings).
logs/: test-run list, WCS fits, photon budget.


SETUP
- Optics: MESSIER option D, exactly as field9 Step 3 (command file pipeline/field9/cmd/cmd_field9_stopD, run with
  eventfile 0): SM is the aperture stop, pupil1 300 mm; mirror radii PM 260.2490818684, SM 92.3969836618,
  TM 188.8203544688 mm, Det 100 mm; 400 mm pupilscreen for the diffraction kick; diffractionmode 1, microroughness 1.
  Field F5 slide of the image surface (on-axis). Monochromatic 480 nm (band 479-481 nm, sed_mono480).
- Atmosphere, background, detector effects, contamination and coating are off.
- Instruments: copies of field9 inst/F5_s1p16 (make_ngc.py inst), with rough_PM/SM/TM.txt set to the case and one
  2094 x 1571 chip of 20 um pixels.
- Cases (the same roughness on PM, SM and TM; B = 1 mm, C = 1.3; sigma_tot = 1.158 x sigma_band, band 1-500/mm):
    smooth: sigma 0 on all three mirrors (microroughness stays on, but a zero sigma gives no scattering)
    s0p1: sigma_band 0.1 nm -> sigma_tot 0.116 nm
    s0p5: 0.5 nm -> 0.58 nm
    s1p0: 1 nm -> 1.16 nm
    s2p0: 2 nm -> 2.32 nm
- Pointing RA 228.9740, Dec +56.3288, rotskypos 0, rottelpos 0.
- Photons: vistime is set so that each sub-run launches 1e8 photons in total over the whole scene
  (calibration: one g = 20 source at vistime 1375000 launches 1e8, counted as 9.99e7 by PhoSim; total scene g = 5.2274,
  vistime 1.697069).


SCENE (scene/, made by build_scene.py --chip-wcs logs/wcs_orient_1e6.json; scene_info.json lists all parameters)
- Disk: scene/disk_ngc5907_1arcsec.fits, 1000 x 1000 pixels at 1"/pixel, normalised to a sum of 1, north up / east left.
  Edge-on disk I(R,z) = I0 (R/hr) K1(R/hr) sech^(2/ns)(ns z / z0) with hr = 90", z0 = 15", ns = 2, truncated at
  |R| = 5 hr, PA 155 deg, total g = 10.51. Peak pixel 20.05 mag/arcsec^2. PhoSim image source: scale 1.0", rotation 0,
  image centre at the galaxy position. In the 1e7 test image the measured disk PA is 155.6 deg.
- Stream: scene/stream_ngc5907_dragonfly.fits, from the public MRF-filtered Dragonfly g image of van Dokkum et al.
  (2019), http://www.astro.yale.edu/dokkum/outgoing/ngc5907/NGC_5907_SloanG_sub.fits.gz (1199 x 926 pixels,
  2.5"/pixel; the download is kept in download/). Zero point 26.83. Processing:
    1. Background2D (64 px mesh, median) subtracted.
    2. Detection on a Gaussian-smoothed copy (sigma 1.5 px): segments at >= 2 sigma and >= 150 pixels.
       Only these segments are kept, with their unsmoothed values; everything else is set to 0.
    3. Only within 15' of the galaxy centre.
    4. The galaxy is removed: pixels where the disk model is brighter than 29 mag/arcsec^2, or |R| <= 495" and
       |z| <= 90", are set to 0.
  Result: total g = 14.66, 24352 pixels kept, faintest kept pixel 28.3 mag/arcsec^2 (the image noise is
  28.4 mag/arcsec^2 per 2.5" pixel). The segmentation is used, rather than clipping negative pixels, because
  clipping noise at 0 would add a fake uniform halo of about 29.4 mag/arcsec^2.
  PhoSim image source: scale 2.5", rotation 0, at the image centre (RA 228.87646, Dec 56.49429).
- Stars: scene/stars_gaia_dr3.csv, Gaia DR3 G < 21 within 1.3 deg (download/gaia_dr3_r1.3deg_G21.csv, Gaia TAP),
  kept if inside the chip footprint: 10708 stars, as point sources.
  G to g: g = G - (0.13518 - 0.46245 x - 0.25171 x^2 + 0.021349 x^3), x = BP-RP clipped to [-0.5, 2.75]
  (Riello et al. 2021, A&A 649, A3, Table C.2). Stars without BP-RP get the median x = 1.413.
  23 Gaia sources on the galaxy disk (disk model brighter than 26 mag/arcsec^2) are dropped: they are mostly parts
  of the galaxy itself (HII regions, disk structure).
- Photon shares: stars 99.21%, disk 0.77%, stream 0.017%. The brightest star (g = 7.49) gets 12.4% of all
  photons, the 5 brightest 34.6%, the 20 brightest 56.3%, stars brighter than g = 10 48.6%. Total stars g = 5.236.


PHOTON BUDGET (step 1, budget.py on the 1e7 test of s1p0; logs/budget_test1e7.json)
- Target: 0.3 mag noise at 31 mag/arcsec^2 in 34" bins (10 x 10 pixels) at |z| = 2-10'.
- A 31 mag/arcsec^2 source gives 2.04e-8 counts per bin per launched photon. The other light in that region
  (stars masked, mostly scattered and stream light) is 30.0 mag/arcsec^2 = 5.19e-8 counts per bin per photon.
- 0.3 mag noise needs about 2.27e9 photons per case (46 signal + 118 other counts per bin); 6.4e8 if only the signal's
  Poisson noise counted.
- 5 cases x 2.3e9 = 115 sub-runs. The 1e7 test took 32 s, so the estimate (about 2.5 h at 3 in parallel) fits in 12 h,
  and the full number was used: 23 x 1e8 = 2.3e9 per case, giving 0.30 mag at 31 mag/arcsec^2 in 34" bins.


RUNS AND RUN TIMES
- Tests: 1e6 orientation run (12 s), 1e7 s1p0 run (32 s); logs/test_runs.txt.
- Main batch (run_ngc.sh 23): 115 sub-runs, 2026-12-19 16:46:18 - 19:07:43 (2 h 21 min), 3 in parallel,
  183-281 s each. All exited 0.
- Reruns (run_rerun.sh): 5 sub-runs, 19:09:00 - 19:16:04, 199-215 s each, all exit 0.
- Seeds: smooth 5001-5023, s0p1 5101-5123, s0p5 5201-5223, s1p0 5301-5323 minus 5307, 5311, 5312 plus 5351-5353,
  s2p0 5401-5423 minus 5418, 5423 plus 5451, 5452 (also in each FITS header).
- Sum of sub-run wall times per case: 4944-5007 s.


SEED CHECKS
Every sub-run was checked, not only one per case.
- First metric (check_combine.py check, seedcheck.csv): S = light at 20"-300" from the 20 brightest stars
  (>= 320" from the chip edges) / light within 10" of them. Nothing was flagged at 5%, but this metric is not
  sensitive: S = 0.1355 already in the smooth case (neighbouring stars and the disk in the annuli), and roughness
  adds only 0.3-5%. A sub-run with almost no scattering changes S by less than 5%.
- Metric used (check_excess.py, seedcheck_excess.csv): the same annuli, with every catalog star of g < 19 masked
  within 15" and the galaxy masked (1200" box). E = annulus light / core light - mean of the smooth case. Each
  sub-run is compared with the median E of the other sub-runs of its case. Flag: |difference| > 5% and > 3 sigma
  (Poisson). Per-sub-run noise: s0p1 54%, s0p5 2.5%, s1p0 0.8%, s2p0 0.3%.
- Flagged and replaced (rejected.txt):
    s1p0 seed 5307: -67%   -> seed 5351
    s1p0 seed 5311: -26%   -> seed 5352
    s1p0 seed 5312: -9%    -> seed 5353
    s2p0 seed 5418: -99% (almost no scattering) -> seed 5451
    s2p0 seed 5423: -7%    -> seed 5452
  The replacements agree with the others. After replacement the sub-run scatter equals the Poisson noise
  (s1p0 0.8%, s2p0 0.3%), and nothing is flagged.
- This is the known PhoSim seed anomaly (some random streams lose part or all of the roughness scattering,
  reproducibly). With many stars in each sub-run it shows up as a range of losses (9-99%), not one fixed factor.
- s0p1 cannot be checked per sub-run (54% noise). As a check of the sums, E scales as sigma^2:
  s0p1 1.58e-5 (prediction from s1p0: 1.52e-5), s0p5 3.83e-4 (3.80e-4), s2p0 6.10e-3 (6.08e-3), s1p0 1.52e-3.
  A sub-run anomaly in s0p1 would change its sum by at most about 4%.
- The smooth case has no roughness scattering; its sub-runs agree within 0.15% in S.


SCRIPTS
build_scene.py (scene), fit_wcs.py (chip WCS from a PhoSim image), make_ngc.py (instruments, catalogs),
budget.py (photon budget), run_ngc.sh (main batch), run_rerun.sh (reruns), check_combine.py (first seed check;
sum of sub-runs into fits/), check_excess.py (seed check used), quicklook.py (figure).
Runs use pipeline/run_phosim.sh with PHOSIM_IMAGE_DIR = scene/ (PhoSim reads the FITS image sources from there).
Paths in the scripts are absolute (/home/irlab/Desktop/changgon/phosim/...).


CAVEATS
- The Dragonfly image already contains the Dragonfly PSF; PhoSim convolves it again with the MESSIER PSF. MRF
  leaves residual blobs at the positions of removed stars; some survive the segmentation.
- The stream image includes any faint halo light that passed the 2 sigma segmentation within 15' and outside the
  galaxy mask; fainter diffuse light (below about 28.3 mag/arcsec^2 per pixel) is not in the scene.
- Only stars inside the chip are simulated; scattered light from bright stars just outside the chip is missing.
- 23 Gaia sources on the disk were dropped (see SCENE).
- "smooth" is sigma 0 with microroughness 1; it has PhoSim diffraction only, which stops at about 2.75" at 480 nm
  (about 11 lambda/D; see pipeline/field9/onaxis/README.txt). Beyond that, all wing light is roughness scattering.
- PhoSim applies the roughness kick to the photon direction before the ray trace (see field9 README); all mirrors
  have the same wing shape.
- The WCS is fitted, not given by PhoSim; positions are good to about 0.35 pixels.
- Seed anomaly: see SEED CHECKS.
