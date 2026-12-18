MESSIER field9: PhoSim PSF wings at 9 field points x 4 microroughness sigma (480 nm)
======================================================================================

Date: 2026-12-18. PhoSim v6.3.1 (stock, tag v6.3.1, commit 9aa8767, no source changes).
All runs went through pipeline/run_phosim.sh, which passes a copy of the command file with
"eventfile 0" instead of "eventfile 1" and sets -o <run>/output -w <run>/work. Run folders are in
/home/irlab/Desktop/changgon/phosim/runs/ (not in git). Paths below are relative to pipeline/field9/
unless they are given in full. The scripts contain absolute paths from the original machine.


1. WHAT WAS RUN (Step 3 specification)
--------------------------------------
- Wavelength 480 nm (optics band 0.479-0.481 um, SED ../sky/sed_mono480.txt).
- diffractionmode 1, microroughness 1. The same sigma on PM, SM and TM, with B = 1 mm and C = 1.3
  (rough_PM/SM/TM.txt: "scattering <sigma m> 0.001 1.3").
- Atmosphere, background, detector, coating and contamination off (command cmd/cmd_field9_stopD).
- 9 fields, X = -2.25, 0, +2.25 deg and Y = +0.75, 0, -0.75 deg:
    F1 (-2.25,+0.75)  F2 (0,+0.75)  F3 (+2.25,+0.75)
    F4 (-2.25, 0)     F5 (0, 0)     F6 (+2.25, 0)
    F7 (-2.25,-0.75)  F8 (0,-0.75)  F9 (+2.25,-0.75)
- sigma = 2.32, 1.16, 0.58 nm: 1e8 photons launched (9.99e7 as PhoSim counts them), one run each.
- sigma = 0.116 nm: 1e9 launched, made as 10 runs of 1e8 with seeds 2001-2010, summed (see section 7).
- Detector: one 42 mm chip, 2100 x 2100 pixels of 20 um, centred on each star. The image surface
  is slid in its own plane by (a, b) per field (field9_make.py), so the star lands on the chip centre.
- Plate scale 0.17189 arcsec/um (f = 1200 mm, measured); 1 pixel = 3.4378 arcsec.
- Photon budget, as approved: option (i), counting 1e8 / 1e9 as launched photons, plus option (iii),
  3 PhoSim runs in parallel.


2. STEP 1 FINDINGS (model vs current design)
--------------------------------------------
- The newest Zemax file on the machine is python_code/src/paris/MESSIER.zmx (2023-05-24), a
  non-sequential model with detectors at the 9 fields.
- Its XY-polynomial mirror coefficients, tilts (-16.5 / +20 / -8.3116 deg) and spacings
  (700 / -700 / 690 mm) are identical to the 2022 file the PhoSim master model came from. So PhoSim
  has the current mirror shapes and layout.
- Differences:
  - Apertures: 2023 file PM 260.249 / SM 92.397 / TM 188.820 mm, against the master's
    211.23 / 94.64 / 133.87 mm.
  - Image plane: the 2023 file has it about 9.4 um further along z and 1.6 um along y. This was
    not applied.
- The 2023 file puts the corner images at 47.152 mm for 2.25 deg and 15.713 mm for 0.75 deg,
  which corresponds to about 1200.3 mm. No 1155.4 mm appears in these files (see the EFL check,
  section 6).


3. STEP 2: GEOMETRY CHECKS AND THE CHOICE OF SETUP "D"
------------------------------------------------------
3a. First attempt, "bigR" (check/, cmd/cmd_field9_bigR)
- Radii PM 260.2491, SM 94.6409 (kept), TM 188.8204, Det 100 mm, with ipoly rescaled.
- Pupil fixed at 400 mm diameter at the front (pupil1 = 200 mm radius).
- On-axis core passed: EE50 0.974 um, EE80 1.916 um, det/launched 0.689.
- Transmission relative to F5:
  - F2 / F8: 92-95%
  - F4 / F6: 72%
  - corners: 69-70%
- Corner centroids were 1.5-2.0 um from Zemax.
- Cause: PhoSim launches every field through a fixed 400 mm pupil at the front, while in Zemax the
  stop is the SM, so off-axis beams overfill PM and TM.
- Not used.

3b. Setup D (used for Step 3): the SM is the real aperture stop
- pupil1 (PhoSim's entrance aperture) enlarged to 300 mm radius.
- Radii:
  - PM 260.2490818684 mm
  - SM 92.3969836618 mm (2023 Zemax stop, paris.txt NSOD line 951)
  - TM 188.8203544688 mm
  - Det 100 mm
- ipoly coefficients rescaled by (R'/R)^(nx+ny) (cmd/cmd_field9_stopD, made by rescale_ipoly.py
  --old 211.231730533365 94.6409226276508 133.872076041151
  --new 260.2490818684 92.3969836618 188.8203544688). The analytic sag is unchanged to 1e-15 mm.
- Every other line of cmd_field9_stopD is the same as cmd_wing480_dm1, except for the
  off-switches listed in section 1.

Pupilscreen
- In PhoSim v6.3.1, the diffraction size in diffractionmode 1 is set by the pupil1 radius
  (photonmanipulate.cpp), not by the beam that is transmitted. With pupil1 = 300 mm alone, the core
  is about 20% too sharp: on-axis EE50 0.807 um.
- Fix, using an instrument feature rather than a source change: each instrument folder has a
  structure.txt with the line "pupilscreen" and a pupilscreen.fits holding the 400 mm pupil.
  - File: stopD/pupilscreen.fits, 1024^2 float32, made by stopD/make_pupilscreen.py.
  - PhoSim reads header cards by number: card 9 DATAMAX = 1, card 10 PADDING = 32, card 11 PSCALE =
    25.6 (so the diffraction kick r = pix*scale*1e-3/(512*20*pad)*lambda matches R = 200 mm).
  - PhoSim's Screen::downsample uses the wrong row stride (screen.cpp:53):
    new[i][j] = 0.25*(P[q] + P[q+256]) with q = 512*i + j. The file was solved by chain recursion so
    that, after this downsample, PhoSim sees exactly its native 400 mm pupil mask. An offline
    emulation gives zero difference (208 pixels).

Check results for D (sigma = 0, 480 nm; stopD/runs.txt, stopD/checks_D.json)
- PhoSim accepts the setup. On-axis det/launched is 0.3517, against 0.3460 for an exact 400 mm
  pupil inside the 300 mm launch disc. This corresponds to an effective entrance radius of about
  201.6 mm.
- On-axis core, D against the pupilscreen control (pupil1 200 with old radii):
  - EE50: 1.030 vs 1.010 um
  - EE80: 1.930 vs 1.882 um
  - FWHM: 1.70 vs 1.73 um
  Compared offline with an ideal Airy pattern (stopD/sampler_compare.py), the pupilscreen sampler is
  within 1-6% for radii holding 30-95% of the light; PhoSim's native sampler is 24% too wide at 90%.
- Centroids against the 2023 Zemax file, fine chip (0.19 um), in um (x, y):
  - F1: -0.78, +0.36
  - F2: +0.16, -0.20
  - F3: +1.10, +0.35 (against the user's values: +1.13, +0.31)
  - F4: +0.44, -0.43
  - F5: +0.16, -0.17
  - F6: -0.11, -0.35
  - F7: +1.36, -0.57 (1.48 total)
  - F8: +0.16, +0.08
  - F9: -1.05, -0.58 (against the user's values: -1.17, -0.63)
  All are within 1.5 um.
- Transmission relative to F5 (42 mm chip, 2e7 launched):
  - F2 / F8: 100.2% / 99.8%
  - F4 / F6: 96.4%
  - F1 / F3: 95.4%
  - F7 / F9: 94.2%
- F1 diagnostics (stopD/run_Ddiag.sh): PM enlarged to 320 gives 97.3%; PM 320 plus TM 240 gives
  100.1%. So the remaining corner loss is beam spill past the design PM edge (about 2.7%) and TM
  edge (about 2%). The design PM/TM apertures were kept, as approved.


4. PER-FIELD TRANSMISSION LOSS IN STEP 3 (detected / launched, relative to F5)
------------------------------------------------------------------------------
The values are the same at every sigma to within 0.0004. F5 det/launched = 0.3522.
  F1 0.953   F2 1.002   F3 0.954
  F4 0.963   F5 1.000   F6 0.964
  F7 0.942   F8 0.998   F9 0.942
So the loss is 4.6% (F1/F3), 3.6% (F4/F6), 5.8% (F7/F9) and none at F2/F8. All tables are
normalised by detected photons.


5. PHOSIM DIFFRACTION IS TRUNCATED AT ABOUT 3 ARCSEC (important caveat)
-----------------------------------------------------------------------
- PhoSim computes the diffraction pattern on a grid only about 8-11 lambda/D wide, with both the
  native and the pupilscreen methods. At 480 nm, lambda/D = 0.25 arcsec, so no diffraction light
  lands beyond about 2-3 arcsec.
- Fraction of light beyond 10 lambda/D:
  - native method: 1.5e-3
  - pupilscreen: 2e-4
  - ideal 400 mm Airy pattern: 2e-2
- So the PhoSim wing beyond 6.7 arcsec is roughness scattering only. The real diffraction wing of a
  400 mm aperture (roughly 1% beyond 6.7 arcsec) is missing and must be added analytically if
  needed.
- This is in PhoSim itself, not specific to setup D. It also applies to the earlier wing480 and
  wing_lam runs.


6. EFL CHECK (efl/)
-------------------
- Method: sigma = 0, fine chip, stars at (+-0.1, 0) and (0, +-0.1) deg. Each chip is placed at the
  predicted image position plus the F5 offset (field9_make.py --xy --ab).
- Local focal length at the field centre (central difference):
  - f_x = 1200.004 mm
  - f_y = 1200.010 mm
- Cross terms (image shift across, per unit tan of field): dY/dtanX = 6.5e-5 mm, dX/dtanY = 2.5e-4 mm.
- Image position / tan(field) from the D fine-chip runs:
  - X at +-2.25 deg: 1200.13 mm
  - Y at +0.75 deg: 1200.36 mm
  - Y at -0.75 deg: 1199.64 mm
  - corners, Y: 1203.8 (F3) and 1196.5 (F9). This is distortion; the plate scale at the centre is
    still 1200 mm.
- Conclusion: the image scale is f = 1200.0 mm (0.17189 arcsec/um). 1155.4 mm is not the image
  scale (1155.4/1200 = 0.963); it is probably Zemax's paraxial EFL of the tilted off-axis system.
- Results are in efl/efl_result.txt.


7. RUNS, PHOTONS, SEEDS, AND THE 1e9 ANOMALY
--------------------------------------------
Parallel test (step3/ptest.sh)
- F1, sigma 2.32 nm, 2e7 photons: one serial run, then two runs at the same time.
- The images are identical pixel for pixel (same default seed). Run time 45 s serial vs 50-51 s
  each in parallel.
- So Step 3 ran 3 at a time (xargs -P 3).

Main Step 3 batch (step3/run_step3.sh 3, 14:46-17:02; step3/runs.txt)
- 36 runs, all exit 0.
- sigma 2.32 / 1.16 / 0.58 nm: vistime 1375000, 9.99e7 launched, about 228 s each.
- sigma 0.116 nm: vistime 13750000, 9.99e8 launched, about 2010 s each.
- These runs use PhoSim's default seed 1000 ("Random seed: 1000" in run.log), so each run is
  deterministic. Runs at the same field but different sigma share the random stream.

1e9 anomaly (the single 1e9 runs were rejected)
- In the single 9.99e8-photon runs at sigma 0.116 nm, five fields had 0.20x the expected scattered
  light, at all radii: f(6.7"-r_max) about 5.1e-6 against 2.5e-5.
  - Affected: F4, F6, F7, F8, F9.
  - Normal: F1, F2, F3, F5, f = 2.47-2.56e-5.
- Expected value: the 1e8 runs give f/sigma^2 = 1.86e-3 per nm^2 at all three larger sigma and all
  fields, which gives 2.5e-5 at 0.116 nm.
- Rechecks (rngcheck/):
  - 1e8-photon reruns of F4, F5, F7 at 0.116 nm (instruments F4/F5/F7_s0p116_1e8) gave 2.47e-5,
    2.50e-5, 2.50e-5. Correct.
  - Saturation is off (saturation 0), and the focal plane counts in 32-bit unsigned int, so this is
    not overflow.
  - An offline emulation of PhoSim's Marsaglia MWC generator (rngcheck/mwc_test.c) found no anomaly
    in 1.2e10 draws.
- The root cause was not found. Treat single PhoSim runs above about 1e8 photons with
  microroughness as unreliable.
- The rejected images and profiles are kept in fits/rejected_1e9/ and runs_csv/rejected_1e9/
  (*_1e9single.*), and the preliminary tables in step3/tables_prelim_with_rejected/.

Fix for sigma 0.116 nm (step3/run_s0116_seeds.sh, 17:09-19:05; step3/runs_s0116_seeds.txt)
- For each field, 10 runs of 9.99e7 photons with seeds 2001-2010: a "seed k" line at the top of the
  catalog cat/seeds/F<f>_s0p116_seed<k>.
- Same instrument and command as the main batch; 3 in parallel; about 226 s each.
- run.log confirms "Random seed: k" for each run.
- One run failed: F1 seed 2004 aborted after 8 s with "double free or corruption" in PhoSim's
  Atmosphere Creator. It was logged in step3/runs_s0116_seeds_failed.txt and rerun alone with the
  same seed (exit 0).
- step3/combine_seeds.py sums the 10 images per field (float64 sum, written as float32) into
  step3/combined/F<f>_s0p116/ (header NCOMB, SEEDS, LAUNCHED). Each sum has 9.99e8 launched.
- Result: f(6.7"-r_max) = 2.47-2.53e-5 at all 9 fields, consistent with sigma^2 scaling.


8. RESULTS SUMMARY
------------------
f(6.7 arcsec - r_max): fraction of detected photons between 6.7" and r_max = 3608.955".
  sigma 2.32 nm : 9.85e-3 (F7) to 1.014e-2 (F2); F5 1.005e-2
  sigma 1.16 nm : 2.449e-3 (F9) to 2.527e-3 (F2); F5 2.498e-3
  sigma 0.58 nm : 6.18e-4 (F7) to 6.39e-4 (F2); F5 6.28e-4
  sigma 0.116 nm: 2.469e-5 (F7) to 2.531e-5 (F6); F5 2.504e-5
f / sigma^2 is about 1.86e-3 per nm^2 at every sigma. The field-to-field spread is about +-1.5%;
the corner/side fields are about 1-2% below F2/F5.

Quadrant asymmetry beyond 100" (out to r_max; quadrants in the Zemax frame), given as
(max - min)/mean, with the Poisson 1-sigma per quadrant in brackets:
  sigma 2.32 nm  [0.4%]: F2 0.7%, F5 0.8%, F8 0.9%; F4 3.7%, F6 3.6%; F1 4.2%, F3 5.2%, F7 5.3%,
                          F9 4.3%
  sigma 1.16 nm  [0.7%]: F2 1.9%, F5 1.0%, F8 1.1%; F4 4.4%, F6 4.4%; F1 5.6%, F3 5.1%, F7 5.1%,
                          F9 5.3%
  sigma 0.58 nm  [1.5%]: 1.5-7.0%, mostly consistent with noise
  sigma 0.116 nm [2.3%]: 1.8-10.4%, dominated by noise (about 1800 counts per quadrant)
- At the higher sigma, the off-axis-in-X fields (F1, F3, F4, F6, F7, F9) have a real asymmetry of
  about 4-5%. The on-axis column (F2, F5, F8) is symmetric to under 1%.
- The pattern is mirror-symmetric between +X and -X fields; for example, F3 has a deficit in Q++ and
  Q+-, and F1 in Q-+ and Q--.

Centroids (mm, Zemax frame, 20 um chip; see runs_summary.csv):
  F1 (-47.1489, 15.7566)  F2 (0.0002, 15.7147)  F3 (47.1501, 15.7566)
  F4 (-47.1521, 0.0455)   F5 (0.0002, 0.0016)   F6 (47.1525, 0.0462)
  F7 (-47.1564, -15.6606) F8 (0.0002, -15.7040) F9 (47.1567, -15.6606)
- These are the same at every sigma to under 0.01 um.
- With 20 um pixels, the centroids carry a pixelation bias of a few um. For accurate positions, use
  the fine-chip values in section 3.


9. OUTPUT FILES
---------------
runs_csv/<label>.csv (36 files; label F<f>_s<sigma>, for example F3_s0p58, F9_s0p116)
- Header lines with: run folder, field, launched, detected, roughness parameters, centroid (pixel
  and mm), r_max, f(6.7"-r_max), and the quadrant counts beyond 100".
- Then 30 rows: r_in, r_out (arcsec), counts, area_arcsec2.
- Annuli are log-spaced from 0.5" to r_max = 3608.955" (the smallest fully-on-chip radius). Each
  pixel is assigned to an annulus by its centre; area = N(pixel centres) x pixel area.
- For F<f>_s0p116, the run folder is step3/combined/F<f>_s0p116 (sum of 10 seeds).

tables/sb_sigma_s2p32.csv, sb_sigma_s1p16.csv, sb_sigma_s0p58.csv, sb_sigma_s0p116.csv
- One table per sigma. Rows are the 30 annuli (r_in, r_out); columns F1..F9.
- Value: counts / (area x detected), i.e. the fraction of detected photons per arcsec^2.

tables/runs_summary.csv
- One row per run: label, field, X, Y, sigma_nm, launched, detected, det/launched, transmission
  relative to F5, centroid X/Y mm, f(6.7"-r_max), quadrant counts Qpp/Qmp/Qmm/Qpm, quadrant spread,
  and Poisson 1/sqrt(N).

fits/<label>.fits.gz (36 files)
- The full 2100 x 2100 electron image of each run (*_e_*.fits.gz from PhoSim).
- For s0p116, the 10-seed sum.
- The rejected single-run 1e9 images are in fits/rejected_1e9/.

step3/profiles_final.json and profile_headers_final.txt: the full per-run profile output.
step3/runlist_final.txt: the run list the tables were made from.


10. CAVEATS
-----------
- The innermost annuli are nan in the tables and CSVs. With 20 um pixels (3.44"), annuli 1-4
  (0.5-1.6") and a few others contain no pixel centres, so their area is 0.
- Centroids from the 20 um chip carry a few-um pixelation bias (section 8).
- The 1e8 runs all use PhoSim's default seed 1000, so runs at the same field and different sigma
  share the random stream.
- Diffraction is truncated at about 3" (section 5): the wing beyond 6.7" is roughness only.
- The single 1e9-photon anomaly is unexplained (section 7). The 0.116 nm results come from 10 x 1e8
  runs with different seeds.
- 2-6% beam spill at the PM/TM edges at the off-axis fields (section 4).
- The 2023 image-plane offset (about 9.5 um focus) was not applied (section 2).


11. SCRIPTS AND FOLDERS
-----------------------
field9_make.py       instrument + catalog generator (copies pipeline/wing480/inst/w480_s0; perturbation
                     from the master v5 model with an in-plane image-surface slide; options --radii,
                     --ab, --xy)
profile_f9.py        radial profiles, centroid, f(6.7"-r_max), quadrants
make_tables.py       per-sigma tables and runs_summary.csv
cmd/                 cmd_field9_stopD (Step 3 command); cmd_field9_bigR / origR, cmd_diag_*
inst/                instrument folders. Step 3 uses inst/F<f>_s<sigma>/ (optics_0.txt with pupil1 300,
                     rough_*.txt, perturbation.txt, focalplanelayout/segmentation for the 42 mm chip,
                     structure.txt, pupilscreen.fits, field9_meta.json)
cat/                 one-star catalogs; cat/seeds/ for the seeded 0.116 nm runs
check/               bigR checks (section 3a)
stopD/               setup D checks, pupilscreen maker, sampler comparison (section 3b)
efl/                 EFL check (section 6)
rngcheck/            1e8 rechecks and the MWC test (section 7)
step3/               run_one.sh, run_step3.sh, ptest.sh, run_s0116_seeds.sh, combine_seeds.py, run lists,
                     logs, combined/ (summed 0.116 nm images)

Reproduce one Step 3 run, for example F3 at sigma 0.58 nm:
  step3/run_one.sh F3_s0p58 3 5.8e-10 1375000 step3/runs.txt
This builds inst/F3_s0p58 (field9_make.py --field 3 --sigma 5.8e-10 --radii 260.2490818684
92.3969836618 188.8203544688 100 --vistime 1375000, then pupil1 300 + structure.txt + pupilscreen.fits)
and runs: run_phosim.sh cat/F3_s0p58 -c cmd/cmd_field9_stopD -i inst/F3_s0p58 --phosim v6.3 --no-events.


APPENDIX: EVERY RUN
-------------------
Run folders are under /home/irlab/Desktop/changgon/phosim/runs/. Each line: name, run folder, exit status and elapsed seconds, launched photons (PhoSim run.log), random seed.

A1. bigR checks (check/runs.txt; sigma 0)
  chk_new_big_F1  20261218_091458_chk_new_big_F1_f9_chk_new_big_F1  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_new_big_F2  20261218_091523_chk_new_big_F2_f9_chk_new_big_F2  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_big_F3  20261218_091550_chk_new_big_F3_f9_chk_new_big_F3  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_big_F4  20261218_091616_chk_new_big_F4_f9_chk_new_big_F4  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_big_F5  20261218_091642_chk_new_big_F5_f9_chk_new_big_F5  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_big_F6  20261218_091709_chk_new_big_F6_f9_chk_new_big_F6  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_big_F7  20261218_091735_chk_new_big_F7_f9_chk_new_big_F7  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_big_F8  20261218_091801_chk_new_big_F8_f9_chk_new_big_F8  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_big_F9  20261218_091828_chk_new_big_F9_f9_chk_new_big_F9  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_fine_F1  20261218_091111_chk_new_fine_F1_f9_chk_new_fine_F1  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_fine_F2  20261218_091136_chk_new_fine_F2_f9_chk_new_fine_F2  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_fine_F3  20261218_091202_chk_new_fine_F3_f9_chk_new_fine_F3  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_new_fine_F4  20261218_091226_chk_new_fine_F4_f9_chk_new_fine_F4  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_new_fine_F5  20261218_091251_chk_new_fine_F5_f9_chk_new_fine_F5  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_fine_F6  20261218_091317_chk_new_fine_F6_f9_chk_new_fine_F6  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  chk_new_fine_F7  20261218_091342_chk_new_fine_F7_f9_chk_new_fine_F7  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_new_fine_F8  20261218_091407_chk_new_fine_F8_f9_chk_new_fine_F8  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_new_fine_F9  20261218_091433_chk_new_fine_F9_f9_chk_new_fine_F9  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_old_big_F1  20261218_091854_chk_old_big_F1_f9_chk_old_big_F1  exit/elapsed_s 0 22 launched 9.95e+06 seed 1000
  chk_old_big_F2  20261218_091918_chk_old_big_F2_f9_chk_old_big_F2  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_old_big_F3  20261218_091945_chk_old_big_F3_f9_chk_old_big_F3  exit/elapsed_s 0 22 launched 9.95e+06 seed 1000
  chk_old_big_F4  20261218_092009_chk_old_big_F4_f9_chk_old_big_F4  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_old_big_F5  20261218_092034_chk_old_big_F5_f9_chk_old_big_F5  exit/elapsed_s 0 26 launched 9.95e+06 seed 1000
  chk_old_big_F6  20261218_092102_chk_old_big_F6_f9_chk_old_big_F6  exit/elapsed_s 0 23 launched 9.95e+06 seed 1000
  chk_old_big_F7  20261218_092127_chk_old_big_F7_f9_chk_old_big_F7  exit/elapsed_s 0 22 launched 9.95e+06 seed 1000
  chk_old_big_F8  20261218_092151_chk_old_big_F8_f9_chk_old_big_F8  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  chk_old_big_F9  20261218_092218_chk_old_big_F9_f9_chk_old_big_F9  exit/elapsed_s 0 22 launched 9.95e+06 seed 1000
  chk_old_fine_F5  20261218_091045_chk_old_fine_F5_f9_chk_old_fine_F5  exit/elapsed_s 0 24 launched 9.95e+06 seed 1000
  diag_SM130_F1  20261218_092318_diag_SM130_F1_f9_diag_SM130_F1  exit/elapsed_s 0 25 launched 9.95e+06 seed 1000
  diag_huge_F1  20261218_092346_diag_huge_F1_f9_diag_huge_F1  exit/elapsed_s 0 27 launched 9.95e+06 seed 1000
  diag_huge_F5  20261218_092415_diag_huge_F5_f9_diag_huge_F5  exit/elapsed_s 0 26 launched 9.95e+06 seed 1000

A2. Setup D checks and F1 diagnostics (stopD/runs.txt; sigma 0)
  Ddiag_PM_big_F1  20261218_141515_Ddiag_PM_big_F1_f9_Ddiag_PM_big_F1  exit/elapsed_s 0 50 launched 2.00e+07 seed 1000
  Ddiag_huge_big_F1  20261218_141425_Ddiag_huge_big_F1_f9_Ddiag_huge_big_F1  exit/elapsed_s 0 49 launched 2.00e+07 seed 1000
  Dnops_fine_F5  20261218_135915_Dnops_fine_F5_f9_Dnops_fine_F5  exit/elapsed_s 0 35 launched 2.00e+07 seed 1000
  D_big_F1  20261218_140750_D_big_F1_f9_D_big_F1  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_big_F2  20261218_140839_D_big_F2_f9_D_big_F2  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_big_F3  20261218_140928_D_big_F3_f9_D_big_F3  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_big_F4  20261218_141016_D_big_F4_f9_D_big_F4  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_big_F5  20261218_140701_D_big_F5_f9_D_big_F5  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_big_F6  20261218_141104_D_big_F6_f9_D_big_F6  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_big_F7  20261218_141153_D_big_F7_f9_D_big_F7  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_big_F8  20261218_141242_D_big_F8_f9_D_big_F8  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_big_F9  20261218_141331_D_big_F9_f9_D_big_F9  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F1  20261218_140040_D_fine_F1_f9_D_fine_F1  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F2  20261218_140128_D_fine_F2_f9_D_fine_F2  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F3  20261218_140215_D_fine_F3_f9_D_fine_F3  exit/elapsed_s 0 48 launched 2.00e+07 seed 1000
  D_fine_F4  20261218_140304_D_fine_F4_f9_D_fine_F4  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F5  20261218_135951_D_fine_F5_f9_D_fine_F5  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  D_fine_F6  20261218_140351_D_fine_F6_f9_D_fine_F6  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F7  20261218_140439_D_fine_F7_f9_D_fine_F7  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F8  20261218_140526_D_fine_F8_f9_D_fine_F8  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  D_fine_F9  20261218_140614_D_fine_F9_f9_D_fine_F9  exit/elapsed_s 0 45 launched 2.00e+07 seed 1000
  ps200_old_fine_F5  20261218_135842_ps200_old_fine_F5_f9_ps200_old_fine_F5  exit/elapsed_s 0 31 launched 9.95e+06 seed 1000

A3. EFL check (efl/runs.txt; sigma 0)
  efl_xm  20261218_144414_efl_xm_f9_efl_xm  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  efl_xp  20261218_144325_efl_xp_f9_efl_xp  exit/elapsed_s 0 47 launched 2.00e+07 seed 1000
  efl_ym  20261218_144549_efl_ym_f9_efl_ym  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000
  efl_yp  20261218_144501_efl_yp_f9_efl_yp  exit/elapsed_s 0 46 launched 2.00e+07 seed 1000

A4. Parallel test (step3/ptest_runs.txt; F1 sigma 2.32 nm)
  ptest_par1  20261218_144221_ptest_F1_f9_ptest_par1  exit/elapsed_s 0 50 launched 2.00e+07 seed 1000
  ptest_par2  20261218_144223_ptest_F1_f9_ptest_par2  exit/elapsed_s 0 51 launched 2.00e+07 seed 1000
  ptest_serial  20261218_144134_ptest_F1_f9_ptest_serial  exit/elapsed_s 0 45 launched 2.00e+07 seed 1000

A5. Main Step 3 batch (step3/runs.txt). The s0p116 runs here are the REJECTED single 1e9 runs
  F1_s0p58  20261218_165008_F1_s0p58_f9_F1_s0p58  exit/elapsed_s 0 226 launched 9.99e+07 seed 1000
  F1_s0p116  20261218_144636_F1_s0p116_f9_F1_s0p116  exit/elapsed_s 0 2022 launched 9.99e+08 seed 1000
  F1_s1p16  20261218_163837_F1_s1p16_f9_F1_s1p16  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F1_s2p32  20261218_162703_F1_s2p32_f9_F1_s2p32  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F2_s0p58  20261218_165039_F2_s0p58_f9_F2_s0p58  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F2_s0p116  20261218_144636_F2_s0p116_f9_F2_s0p116  exit/elapsed_s 0 2024 launched 9.99e+08 seed 1000
  F2_s1p16  20261218_163903_F2_s1p16_f9_F2_s1p16  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  F2_s2p32  20261218_162727_F2_s2p32_f9_F2_s2p32  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F3_s0p58  20261218_165040_F3_s0p58_f9_F3_s0p58  exit/elapsed_s 0 226 launched 9.99e+07 seed 1000
  F3_s0p116  20261218_144636_F3_s0p116_f9_F3_s0p116  exit/elapsed_s 0 2022 launched 9.99e+08 seed 1000
  F3_s1p16  20261218_163905_F3_s1p16_f9_F3_s1p16  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F3_s2p32  20261218_162727_F3_s2p32_f9_F3_s2p32  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  F4_s0p58  20261218_165357_F4_s0p58_f9_F4_s0p58  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  F4_s0p116  20261218_152021_F4_s0p116_f9_F4_s0p116  exit/elapsed_s 0 2012 launched 9.99e+08 seed 1000
  F4_s1p16  20261218_164228_F4_s1p16_f9_F4_s1p16  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F4_s2p32  20261218_163053_F4_s2p32_f9_F4_s2p32  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F5_s0p58  20261218_165429_F5_s0p58_f9_F5_s0p58  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F5_s0p116  20261218_152021_F5_s0p116_f9_F5_s0p116  exit/elapsed_s 0 1997 launched 9.99e+08 seed 1000
  F5_s1p16  20261218_164254_F5_s1p16_f9_F5_s1p16  exit/elapsed_s 0 231 launched 9.99e+07 seed 1000
  F5_s2p32  20261218_163118_F5_s2p32_f9_F5_s2p32  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  F6_s0p58  20261218_165431_F6_s0p58_f9_F6_s0p58  exit/elapsed_s 0 227 launched 9.99e+07 seed 1000
  F6_s0p116  20261218_152022_F6_s0p116_f9_F6_s0p116  exit/elapsed_s 0 2002 launched 9.99e+08 seed 1000
  F6_s1p16  20261218_164255_F6_s1p16_f9_F6_s1p16  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  F6_s2p32  20261218_163119_F6_s2p32_f9_F6_s2p32  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F7_s0p58  20261218_165748_F7_s0p58_f9_F7_s0p58  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F7_s0p116  20261218_155340_F7_s0p116_f9_F7_s0p116  exit/elapsed_s 0 2000 launched 9.99e+08 seed 1000
  F7_s1p16  20261218_164619_F7_s1p16_f9_F7_s1p16  exit/elapsed_s 0 226 launched 9.99e+07 seed 1000
  F7_s2p32  20261218_163446_F7_s2p32_f9_F7_s2p32  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  F8_s0p58  20261218_165820_F8_s0p58_f9_F8_s0p58  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F8_s0p116  20261218_155347_F8_s0p116_f9_F8_s0p116  exit/elapsed_s 0 2017 launched 9.99e+08 seed 1000
  F8_s1p16  20261218_164645_F8_s1p16_f9_F8_s1p16  exit/elapsed_s 0 232 launched 9.99e+07 seed 1000
  F8_s2p32  20261218_163509_F8_s2p32_f9_F8_s2p32  exit/elapsed_s 0 231 launched 9.99e+07 seed 1000
  F9_s0p58  20261218_165822_F9_s0p58_f9_F9_s0p58  exit/elapsed_s 0 226 launched 9.99e+07 seed 1000
  F9_s0p116  20261218_155356_F9_s0p116_f9_F9_s0p116  exit/elapsed_s 0 2009 launched 9.99e+08 seed 1000
  F9_s1p16  20261218_164647_F9_s1p16_f9_F9_s1p16  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  F9_s2p32  20261218_163512_F9_s2p32_f9_F9_s2p32  exit/elapsed_s 0 231 launched 9.99e+07 seed 1000

A6. 1e8 rechecks at sigma 0.116 nm (rngcheck/runs.txt)
  F4_s0p116_1e8  20261218_170431_F4_s0p116_1e8_f9_F4_s0p116_1e8  exit/elapsed_s 0 231 launched 9.99e+07 seed 1000
  F5_s0p116_1e8  20261218_170431_F5_s0p116_1e8_f9_F5_s0p116_1e8  exit/elapsed_s 0 233 launched 9.99e+07 seed 1000
  F7_s0p116_1e8  20261218_170431_F7_s0p116_1e8_f9_F7_s0p116_1e8  exit/elapsed_s 0 232 launched 9.99e+07 seed 1000

A7. sigma 0.116 nm seed runs, summed per field (step3/runs_s0116_seeds.txt)
  F1_s0p116_seed2001  20261218_170859_F1_s0p116_f9_F1_s0p116_seed2001  exit/elapsed_s 0 232 launched 9.99e+07 seed 2001
  F1_s0p116_seed2002  20261218_170859_F1_s0p116_f9_F1_s0p116_seed2002  exit/elapsed_s 0 232 launched 9.99e+07 seed 2002
  F1_s0p116_seed2003  20261218_170859_F1_s0p116_f9_F1_s0p116_seed2003  exit/elapsed_s 0 231 launched 9.99e+07 seed 2003
  F1_s0p116_seed2004  20261218_190509_F1_s0p116_f9_F1_s0p116_seed2004  exit/elapsed_s 0 203 launched 9.99e+07 seed 2004
  F1_s0p116_seed2005  20261218_171253_F1_s0p116_f9_F1_s0p116_seed2005  exit/elapsed_s 0 227 launched 9.99e+07 seed 2005
  F1_s0p116_seed2006  20261218_171254_F1_s0p116_f9_F1_s0p116_seed2006  exit/elapsed_s 0 227 launched 9.99e+07 seed 2006
  F1_s0p116_seed2007  20261218_171301_F1_s0p116_f9_F1_s0p116_seed2007  exit/elapsed_s 0 230 launched 9.99e+07 seed 2007
  F1_s0p116_seed2008  20261218_171642_F1_s0p116_f9_F1_s0p116_seed2008  exit/elapsed_s 0 229 launched 9.99e+07 seed 2008
  F1_s0p116_seed2009  20261218_171643_F1_s0p116_f9_F1_s0p116_seed2009  exit/elapsed_s 0 228 launched 9.99e+07 seed 2009
  F1_s0p116_seed2010  20261218_171653_F1_s0p116_f9_F1_s0p116_seed2010  exit/elapsed_s 0 227 launched 9.99e+07 seed 2010
  F2_s0p116_seed2001  20261218_172033_F2_s0p116_f9_F2_s0p116_seed2001  exit/elapsed_s 0 231 launched 9.99e+07 seed 2001
  F2_s0p116_seed2002  20261218_172034_F2_s0p116_f9_F2_s0p116_seed2002  exit/elapsed_s 0 229 launched 9.99e+07 seed 2002
  F2_s0p116_seed2003  20261218_172043_F2_s0p116_f9_F2_s0p116_seed2003  exit/elapsed_s 0 227 launched 9.99e+07 seed 2003
  F2_s0p116_seed2004  20261218_172425_F2_s0p116_f9_F2_s0p116_seed2004  exit/elapsed_s 0 228 launched 9.99e+07 seed 2004
  F2_s0p116_seed2005  20261218_172426_F2_s0p116_f9_F2_s0p116_seed2005  exit/elapsed_s 0 228 launched 9.99e+07 seed 2005
  F2_s0p116_seed2006  20261218_172434_F2_s0p116_f9_F2_s0p116_seed2006  exit/elapsed_s 0 226 launched 9.99e+07 seed 2006
  F2_s0p116_seed2007  20261218_172815_F2_s0p116_f9_F2_s0p116_seed2007  exit/elapsed_s 0 229 launched 9.99e+07 seed 2007
  F2_s0p116_seed2008  20261218_172817_F2_s0p116_f9_F2_s0p116_seed2008  exit/elapsed_s 0 229 launched 9.99e+07 seed 2008
  F2_s0p116_seed2009  20261218_172823_F2_s0p116_f9_F2_s0p116_seed2009  exit/elapsed_s 0 226 launched 9.99e+07 seed 2009
  F2_s0p116_seed2010  20261218_173207_F2_s0p116_f9_F2_s0p116_seed2010  exit/elapsed_s 0 231 launched 9.99e+07 seed 2010
  F3_s0p116_seed2001  20261218_173208_F3_s0p116_f9_F3_s0p116_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  F3_s0p116_seed2002  20261218_173211_F3_s0p116_f9_F3_s0p116_seed2002  exit/elapsed_s 0 233 launched 9.99e+07 seed 2002
  F3_s0p116_seed2003  20261218_173600_F3_s0p116_f9_F3_s0p116_seed2003  exit/elapsed_s 0 231 launched 9.99e+07 seed 2003
  F3_s0p116_seed2004  20261218_173600_F3_s0p116_f9_F3_s0p116_seed2004  exit/elapsed_s 0 230 launched 9.99e+07 seed 2004
  F3_s0p116_seed2005  20261218_173606_F3_s0p116_f9_F3_s0p116_seed2005  exit/elapsed_s 0 228 launched 9.99e+07 seed 2005
  F3_s0p116_seed2006  20261218_173952_F3_s0p116_f9_F3_s0p116_seed2006  exit/elapsed_s 0 228 launched 9.99e+07 seed 2006
  F3_s0p116_seed2007  20261218_173954_F3_s0p116_f9_F3_s0p116_seed2007  exit/elapsed_s 0 228 launched 9.99e+07 seed 2007
  F3_s0p116_seed2008  20261218_173956_F3_s0p116_f9_F3_s0p116_seed2008  exit/elapsed_s 0 230 launched 9.99e+07 seed 2008
  F3_s0p116_seed2009  20261218_174342_F3_s0p116_f9_F3_s0p116_seed2009  exit/elapsed_s 0 228 launched 9.99e+07 seed 2009
  F3_s0p116_seed2010  20261218_174344_F3_s0p116_f9_F3_s0p116_seed2010  exit/elapsed_s 0 230 launched 9.99e+07 seed 2010
  F4_s0p116_seed2001  20261218_174348_F4_s0p116_f9_F4_s0p116_seed2001  exit/elapsed_s 0 228 launched 9.99e+07 seed 2001
  F4_s0p116_seed2002  20261218_174733_F4_s0p116_f9_F4_s0p116_seed2002  exit/elapsed_s 0 229 launched 9.99e+07 seed 2002
  F4_s0p116_seed2003  20261218_174736_F4_s0p116_f9_F4_s0p116_seed2003  exit/elapsed_s 0 229 launched 9.99e+07 seed 2003
  F4_s0p116_seed2004  20261218_174738_F4_s0p116_f9_F4_s0p116_seed2004  exit/elapsed_s 0 229 launched 9.99e+07 seed 2004
  F4_s0p116_seed2005  20261218_175124_F4_s0p116_f9_F4_s0p116_seed2005  exit/elapsed_s 0 229 launched 9.99e+07 seed 2005
  F4_s0p116_seed2006  20261218_175127_F4_s0p116_f9_F4_s0p116_seed2006  exit/elapsed_s 0 229 launched 9.99e+07 seed 2006
  F4_s0p116_seed2007  20261218_175129_F4_s0p116_f9_F4_s0p116_seed2007  exit/elapsed_s 0 230 launched 9.99e+07 seed 2007
  F4_s0p116_seed2008  20261218_175515_F4_s0p116_f9_F4_s0p116_seed2008  exit/elapsed_s 0 228 launched 9.99e+07 seed 2008
  F4_s0p116_seed2009  20261218_175519_F4_s0p116_f9_F4_s0p116_seed2009  exit/elapsed_s 0 232 launched 9.99e+07 seed 2009
  F4_s0p116_seed2010  20261218_175521_F4_s0p116_f9_F4_s0p116_seed2010  exit/elapsed_s 0 231 launched 9.99e+07 seed 2010
  F5_s0p116_seed2001  20261218_175905_F5_s0p116_f9_F5_s0p116_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  F5_s0p116_seed2002  20261218_175914_F5_s0p116_f9_F5_s0p116_seed2002  exit/elapsed_s 0 226 launched 9.99e+07 seed 2002
  F5_s0p116_seed2003  20261218_175915_F5_s0p116_f9_F5_s0p116_seed2003  exit/elapsed_s 0 228 launched 9.99e+07 seed 2003
  F5_s0p116_seed2004  20261218_180258_F5_s0p116_f9_F5_s0p116_seed2004  exit/elapsed_s 0 231 launched 9.99e+07 seed 2004
  F5_s0p116_seed2005  20261218_180303_F5_s0p116_f9_F5_s0p116_seed2005  exit/elapsed_s 0 232 launched 9.99e+07 seed 2005
  F5_s0p116_seed2006  20261218_180306_F5_s0p116_f9_F5_s0p116_seed2006  exit/elapsed_s 0 229 launched 9.99e+07 seed 2006
  F5_s0p116_seed2007  20261218_180651_F5_s0p116_f9_F5_s0p116_seed2007  exit/elapsed_s 0 229 launched 9.99e+07 seed 2007
  F5_s0p116_seed2008  20261218_180657_F5_s0p116_f9_F5_s0p116_seed2008  exit/elapsed_s 0 230 launched 9.99e+07 seed 2008
  F5_s0p116_seed2009  20261218_180658_F5_s0p116_f9_F5_s0p116_seed2009  exit/elapsed_s 0 228 launched 9.99e+07 seed 2009
  F5_s0p116_seed2010  20261218_181042_F5_s0p116_f9_F5_s0p116_seed2010  exit/elapsed_s 0 229 launched 9.99e+07 seed 2010
  F6_s0p116_seed2001  20261218_181048_F6_s0p116_f9_F6_s0p116_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  F6_s0p116_seed2002  20261218_181050_F6_s0p116_f9_F6_s0p116_seed2002  exit/elapsed_s 0 229 launched 9.99e+07 seed 2002
  F6_s0p116_seed2003  20261218_181433_F6_s0p116_f9_F6_s0p116_seed2003  exit/elapsed_s 0 231 launched 9.99e+07 seed 2003
  F6_s0p116_seed2004  20261218_181441_F6_s0p116_f9_F6_s0p116_seed2004  exit/elapsed_s 0 228 launched 9.99e+07 seed 2004
  F6_s0p116_seed2005  20261218_181442_F6_s0p116_f9_F6_s0p116_seed2005  exit/elapsed_s 0 229 launched 9.99e+07 seed 2005
  F6_s0p116_seed2006  20261218_181826_F6_s0p116_f9_F6_s0p116_seed2006  exit/elapsed_s 0 230 launched 9.99e+07 seed 2006
  F6_s0p116_seed2007  20261218_181831_F6_s0p116_f9_F6_s0p116_seed2007  exit/elapsed_s 0 229 launched 9.99e+07 seed 2007
  F6_s0p116_seed2008  20261218_181834_F6_s0p116_f9_F6_s0p116_seed2008  exit/elapsed_s 0 228 launched 9.99e+07 seed 2008
  F6_s0p116_seed2009  20261218_182219_F6_s0p116_f9_F6_s0p116_seed2009  exit/elapsed_s 0 229 launched 9.99e+07 seed 2009
  F6_s0p116_seed2010  20261218_182222_F6_s0p116_f9_F6_s0p116_seed2010  exit/elapsed_s 0 229 launched 9.99e+07 seed 2010
  F7_s0p116_seed2001  20261218_182224_F7_s0p116_f9_F7_s0p116_seed2001  exit/elapsed_s 0 231 launched 9.99e+07 seed 2001
  F7_s0p116_seed2002  20261218_182610_F7_s0p116_f9_F7_s0p116_seed2002  exit/elapsed_s 0 229 launched 9.99e+07 seed 2002
  F7_s0p116_seed2003  20261218_182613_F7_s0p116_f9_F7_s0p116_seed2003  exit/elapsed_s 0 231 launched 9.99e+07 seed 2003
  F7_s0p116_seed2004  20261218_182617_F7_s0p116_f9_F7_s0p116_seed2004  exit/elapsed_s 0 229 launched 9.99e+07 seed 2004
  F7_s0p116_seed2005  20261218_183001_F7_s0p116_f9_F7_s0p116_seed2005  exit/elapsed_s 0 230 launched 9.99e+07 seed 2005
  F7_s0p116_seed2006  20261218_183006_F7_s0p116_f9_F7_s0p116_seed2006  exit/elapsed_s 0 227 launched 9.99e+07 seed 2006
  F7_s0p116_seed2007  20261218_183009_F7_s0p116_f9_F7_s0p116_seed2007  exit/elapsed_s 0 230 launched 9.99e+07 seed 2007
  F7_s0p116_seed2008  20261218_183354_F7_s0p116_f9_F7_s0p116_seed2008  exit/elapsed_s 0 228 launched 9.99e+07 seed 2008
  F7_s0p116_seed2009  20261218_183356_F7_s0p116_f9_F7_s0p116_seed2009  exit/elapsed_s 0 231 launched 9.99e+07 seed 2009
  F7_s0p116_seed2010  20261218_183402_F7_s0p116_f9_F7_s0p116_seed2010  exit/elapsed_s 0 231 launched 9.99e+07 seed 2010
  F8_s0p116_seed2001  20261218_183744_F8_s0p116_f9_F8_s0p116_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  F8_s0p116_seed2002  20261218_183749_F8_s0p116_f9_F8_s0p116_seed2002  exit/elapsed_s 0 230 launched 9.99e+07 seed 2002
  F8_s0p116_seed2003  20261218_183755_F8_s0p116_f9_F8_s0p116_seed2003  exit/elapsed_s 0 230 launched 9.99e+07 seed 2003
  F8_s0p116_seed2004  20261218_184136_F8_s0p116_f9_F8_s0p116_seed2004  exit/elapsed_s 0 230 launched 9.99e+07 seed 2004
  F8_s0p116_seed2005  20261218_184141_F8_s0p116_f9_F8_s0p116_seed2005  exit/elapsed_s 0 231 launched 9.99e+07 seed 2005
  F8_s0p116_seed2006  20261218_184147_F8_s0p116_f9_F8_s0p116_seed2006  exit/elapsed_s 0 228 launched 9.99e+07 seed 2006
  F8_s0p116_seed2007  20261218_184529_F8_s0p116_f9_F8_s0p116_seed2007  exit/elapsed_s 0 229 launched 9.99e+07 seed 2007
  F8_s0p116_seed2008  20261218_184534_F8_s0p116_f9_F8_s0p116_seed2008  exit/elapsed_s 0 230 launched 9.99e+07 seed 2008
  F8_s0p116_seed2009  20261218_184537_F8_s0p116_f9_F8_s0p116_seed2009  exit/elapsed_s 0 231 launched 9.99e+07 seed 2009
  F8_s0p116_seed2010  20261218_184921_F8_s0p116_f9_F8_s0p116_seed2010  exit/elapsed_s 0 232 launched 9.99e+07 seed 2010
  F9_s0p116_seed2001  20261218_184926_F9_s0p116_f9_F9_s0p116_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  F9_s0p116_seed2002  20261218_184930_F9_s0p116_f9_F9_s0p116_seed2002  exit/elapsed_s 0 227 launched 9.99e+07 seed 2002
  F9_s0p116_seed2003  20261218_185315_F9_s0p116_f9_F9_s0p116_seed2003  exit/elapsed_s 0 230 launched 9.99e+07 seed 2003
  F9_s0p116_seed2004  20261218_185319_F9_s0p116_f9_F9_s0p116_seed2004  exit/elapsed_s 0 230 launched 9.99e+07 seed 2004
  F9_s0p116_seed2005  20261218_185319_F9_s0p116_f9_F9_s0p116_seed2005  exit/elapsed_s 0 231 launched 9.99e+07 seed 2005
  F9_s0p116_seed2006  20261218_185707_F9_s0p116_f9_F9_s0p116_seed2006  exit/elapsed_s 0 227 launched 9.99e+07 seed 2006
  F9_s0p116_seed2007  20261218_185711_F9_s0p116_f9_F9_s0p116_seed2007  exit/elapsed_s 0 228 launched 9.99e+07 seed 2007
  F9_s0p116_seed2008  20261218_185712_F9_s0p116_f9_F9_s0p116_seed2008  exit/elapsed_s 0 230 launched 9.99e+07 seed 2008
  F9_s0p116_seed2009  20261218_190057_F9_s0p116_f9_F9_s0p116_seed2009  exit/elapsed_s 0 214 launched 9.99e+07 seed 2009
  F9_s0p116_seed2010  20261218_190101_F9_s0p116_f9_F9_s0p116_seed2010  exit/elapsed_s 0 217 launched 9.99e+07 seed 2010

A8. Failed run (replaced by the rerun listed in A7)
  F1_s0p116_seed2004 20261218_171252_F1_s0p116_f9_F1_s0p116_seed2004  exit=1 (double free in Atmosphere Creator after 8 s; rerun)

A9. Combined sigma 0.116 nm images (step3/runlist_combined.txt)
  F1_s0p116 step3/combined/F1_s0p116 inst/F1_s0p116
  F2_s0p116 step3/combined/F2_s0p116 inst/F2_s0p116
  F3_s0p116 step3/combined/F3_s0p116 inst/F3_s0p116
  F4_s0p116 step3/combined/F4_s0p116 inst/F4_s0p116
  F5_s0p116 step3/combined/F5_s0p116 inst/F5_s0p116
  F6_s0p116 step3/combined/F6_s0p116 inst/F6_s0p116
  F7_s0p116 step3/combined/F7_s0p116 inst/F7_s0p116
  F8_s0p116 step3/combined/F8_s0p116 inst/F8_s0p116
  F9_s0p116 step3/combined/F9_s0p116 inst/F9_s0p116
