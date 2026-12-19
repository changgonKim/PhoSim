field9/onaxis: on-axis (F5) PhoSim runs unified to the field9 option-D setup
=============================================================================

Date: 2026-12-19. PhoSim v6.3.1 (stock).

Setup (identical to field9 Step 3; see ../README.txt):
- cmd/cmd_field9_stopD, run with eventfile 0.
- SM is the aperture stop; pupil1 300 mm.
- Mirror radii PM 260.2490818684, SM 92.3969836618, TM 188.8203544688 mm; Det 100 mm.
- 400 mm pupilscreen; diffractionmode 1; microroughness 1.
- Atmosphere, background, detector, coating and contamination off.
- Chip: 2100 x 2100 pixels of 20 um (0.17189 arcsec/um, 3.4378"/pix).
- Field F5, with the F5 image-surface slide.

Instruments are made by onaxis_make.py (a copy of ../permirror/permirror_make.py; only OUT differs).
pupil1 = 300, structure.txt and pupilscreen.fits are added by run_onaxis.sh.


CASES (the same sigma_tot on PM, SM and TM; PhoSim input = sigma_tot = 1.158 x sigma_band, 1-500/mm)
- R0: sigma_band 0.1 nm -> sigma_tot 0.116 nm; B 1 mm, C 1.3
- R1: 0.5 -> 0.58 nm
- R2: 1.0 -> 1.16 nm
- R3: 2.0 -> 2.32 nm
- R4: 5.0 -> 5.79 nm
- W: sigma_tot 1.00 nm, B 46 mm, C 3.1
- S: smooth, sigma 0 (no roughness scattering)

Wavelengths: 200, 480, 1000 nm. For 200 and 1000 nm the optics band is 199-201 / 999-1001 nm and the SED
is sed_mono200 / sed_mono1000.

Reused at 480 nm, from field9 F5 (step3/runlist_final.txt):
- R0 = F5_s0p116 (10 x 1e8, seeds 2001-2010, summed)
- R1 = F5_s0p58
- R2 = F5_s1p16
- R3 = F5_s2p32

New: 17 cases.
- Single cases: 1e8 photons (vistime 1375000, 9.99e7 launched). PhoSim default seed 1000, plus seed 2001 as
  a check.
- R0 at 200 and 1000 nm: 10 x 1e8 with seeds 2001-2010, summed.


SEED CHECKS (../tables/onaxis_seedcheck.csv)
- Each run is compared with the median of the runs of its case.
- Metric: f(6.7"-3609") at 200 and 480 nm; f(30"-3609") at 1000 nm, where PhoSim's diffraction core reaches
  about 5.6".
- Flag: |difference| > 5%.
- Results:
  - R3 200 nm, seed 1000: 0.385 x the others. Seeds 2001 and 2002 agree. Used: seed 2001.
  - R4 480 nm, seed 1000: 0.385 x the others. Seeds 2001 and 2002 agree. Used: seed 2001.
  - W 480 nm, seed 2001: 0.34 x. Seeds 1000 and 2002 agree. Used: seed 1000.
  - R0 200 nm, seed 2009: -13% (8 sigma). Replaced in the sum by seed 2011.
  - R0 1000 nm: seeds 2003, 2004, 2006, 2007 and 2009 are flagged at 5-8%. This is Poisson noise (7-8% per
    seed, every difference under 1.1 sigma); all 10 seeds are kept.
  - All other single-case checks agree within 1.6%.
  - The smooth runs have no light at all in the metric range with either seed (the value is 0, so the
    relative difference is undefined).
- The low-scattering anomaly again appears with a fixed factor (0.385, as for TM 480 nm, seed 1000, in
  ../permirror). It is reproducible for a given seed and configuration, and the cause is unknown.
- The chosen run for each case is listed in chosen_runs.json.


PRODUCTS (pipeline/field9/)
tables/sb_onaxis_<case>_<lambda>.csv (21 files)
    30 log annuli from 0.5" to 3608.955" (as profile_f9.py): r_in, r_out, counts, area_arcsec2, and
    sb = counts/(area*detected), the fraction of detected photons per arcsec^2.
fits/onaxis_<case>_<lambda>.fits.gz (21 files)
    The PhoSim electron image of the chosen run. For R0 200/1000 nm, the 10-seed sum (header NCOMB, SEEDS,
    LAUNCHED).
tables/onaxis_summary.csv
    For each case and wavelength: sigma, B, C, launched, detected, det/launched, f(6.7"-3609"),
    f(30"-3609"), and the chosen run. For the smooth runs, it also gives the radius beyond which no light
    falls on the 20 um chip (pixel-limited).
tables/onaxis_wingstop_smooth.csv
    Where the smooth PSF stops, measured on the fine chip (0.0333"/pix, 1e6 photons):
    - 200 nm: all but 1e-5 of the light within 1.27"; outermost lit pixel 1.36" (13 lambda/D)
    - 480 nm: 2.71"; 2.75" (11.1 lambda/D)
    - 1000 nm: 5.55"; 5.64" (10.9 lambda/D)
    Beyond this radius the smooth PSF has no light at all: PhoSim's diffraction pattern is truncated at
    about 11 lambda/D.
tables/onaxis_seedcheck.csv: the seed checks above.


BEAM FOOTPRINTS (footprint/, on-axis, smooth, 480 nm, option-D)
Measured from a PhoSim event file:
- run: 1e5 launched, seed 3001, eventfile on, in /home/irlab/Desktop/changgon/phosim/runs/ (footprint/run.txt;
  the 16 MB event file is not copied here);
- only the 35199 photons that reach the detector are used;
- each mirror's hit points are fitted with a plane, and the footprint is measured in that plane
  (footprint/footprint.py).

Results:
- entrance (pupil1 plane): 416.0 x 389.7 mm, equal-area circle diameter 402.9 mm
- PM: 416.1 x 407.1 mm, equal-area diameter 411.4 mm
- SM: 182.3 x 182.3 mm, equal-area diameter 182.2 mm (the stop; design clear aperture 184.8 mm)
- TM: 272.5 x 257.8 mm, equal-area diameter 265.3 mm

The SM value is 1.4% below the stop diameter. This comes from projecting the curved freeform surface onto
the fitted plane and from sampling the edge with 35k points. The other diameters carry a similar small
underestimate.

For a pupil-scaling mapping, the beam-size ratios to the 402.9 mm entrance pupil are:
PM 1.021, SM 0.452, TM 0.658.


RUNS AND RUNTIME
- runs.txt lists all 54 runs. All exited 0; each has run.log, cmd.txt and exit_status in its folder under
  /home/irlab/Desktop/changgon/phosim/runs/.
- The 50 main runs took 15:46:24-16:45:52 (59.5 min) at 3 in parallel, 190-225 s each.
- The 4 extra runs (seeds 2002 and 2011) took about 280 s each at 16:47-16:52, with 7 jobs on the machine.
- Fine-chip runs: runs_fine.txt, 13 s each. Footprint run: 10 s.
- Scripts: run_onaxis.sh, analyze_onaxis.py (analyze_onaxis_v1.py is the first version, whose R0 seed check
  used the peak pixel instead of the centroid; superseded), onaxis_make.py, footprint/footprint.py.
- Profiles: profiles_onaxis.json, runs_csv/, profile_headers.txt.


CAVEATS
- PhoSim's diffraction stops at about 11 lambda/D, so the wing beyond that is roughness scattering only.
- At 1000 nm, f(6.7"-3609") still includes the diffraction core edge (2.1e-4 in the smooth run).
  f(30"-3609") is the clean roughness number.
- At 1000 nm a large part of the scattered light falls beyond 3609".
- For W (B = 46 mm) the scattering kicks are only about lambda/B (0.9-4.5"), so most of its scattered light stays
  inside 6.7".
