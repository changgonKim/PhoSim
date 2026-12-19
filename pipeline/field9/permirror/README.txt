field9/permirror: microroughness on ONE mirror at a time, field F5, 200 / 480 / 1000 nm
=====================================================================================

Date: 2026-12-19. PhoSim v6.3.1 (stock). Same option-D setup as field9 Step 3 (see ../README.txt):
cmd/cmd_field9_stopD, SM as stop, pupil1 = 300 mm, PM/SM/TM 260.2490818684 / 92.3969836618 /
188.8203544688 mm, Det 100 mm, 400 mm pupilscreen, diffractionmode 1, microroughness 1,
B = 1 mm, C = 1.3, 2100 x 2100 chip of 20 um, centred on F5 (0, 0).

Roughness on one mirror only: sigma_tot = 1.158e-9 m (= sigma_band 1 nm over 1-500/mm) on PM, SM or TM.
The other two mirrors have "scattering 0.0 0.001 1.3" (sigma 0, so scatteringFraction = 0: no
scattering). Wavelengths 200, 480, 1000 nm: optics band lam-1..lam+1 nm and SED ../sky/sed_mono<lam>.txt,
as in the earlier wing_lam runs. vistime 1375000 -> 9.99e7 photons launched per run. 3 runs in parallel.

Instrument + catalog maker: permirror_make.py (a copy of ../field9_make.py with --sigma-pm, --sigma-sm,
--sigma-tm and --lam). Run script: run_permirror.sh. Instruments in inst/permirror_<M>_<lam>/, catalogs
in cat/.


HOW PHOSIM APPLIES THE MICROROUGHNESS KICK (source check, v6.3.1)
-----------------------------------------------------------------
- photonloop.cpp:380-386: before the ray trace, for every MIRROR surface kq, largeAngleScattering() adds
  a kick to the vector largeAngle. Then secondKick() (diffraction) adds its own kick.
- photonloop.cpp:429-430: angle += largeAngle + shift, i.e. all the kicks are added to the photon's
  incoming (sky) direction at the entrance, before any mirror is traced. The ray is then traced
  through the telescope with that direction.
- So the kick is a sky-angle kick, not a direction change at the mirror. A scattered photon is imaged
  as if it came from a star displaced on the sky by the kick angle.
- photonmanipulate.cpp:68-94 (largeAngleScattering):
  - probability: scatteringFraction = 1 - exp(-(4 pi sigma cos(theta_I) / lambda)^2);
  - kick size: r = index/65536 * 40 * lambda / b, with index drawn from the profile
    x / (1 + x^2)^((C+1)/2), x in 0..40 (telescopesetup.cpp:1048-1063);
  - an accept/reject factor (cos theta_I + cos theta)^2/(1 + cos theta_I)^2 * 0.9 cos theta_I / cos theta;
  - the kick direction phi is then drawn uniformly, independent of the reject step.
- cos(theta_I) = surface.costotal[k]/surface.coscount[k], a running mean of the incidence cosine of the
  photons reflected so far at that mirror (photonloop.cpp:882-883).
- Consequence: in PhoSim the per-mirror wings have the SAME shape. They differ only in amplitude, by
  cos^2(theta_I) of each mirror, plus a very weak shape term from the accept/reject factor. An offline
  copy of the sampler (scat_mc.py) shows that term changes P(kick > 6.7, 30, 100, 300, 1000") by
  under 1% for theta_I = 0-30 deg at all three wavelengths.
- Physically this is a simplification: a scattering angle theta at a mirror whose beam footprint has
  diameter D_k corresponds to a sky angle of about theta * D_k / D_entrance (pupil magnification),
  and mirrors away from a pupil spread the light differently again. PhoSim does not model this; for
  example, the SM wing (beam about 185 mm across vs the 400 mm entrance pupil) would be about 0.46x
  narrower on the sky in a pupil-scaling picture. The PhoSim per-mirror results therefore cannot
  show a per-mirror shape difference.


RESULTS (one 9.99e7-photon run per case; tables/permirror_summary.csv)
-----------------------------------------------------------------------
det/launched is 0.3521-0.3523 in all runs (as field9 F5, 0.3522).
f(6.7"-r_max), r_max = 3608.955" (fraction of detected photons):
  200 nm : PM 4.808e-3, SM 4.642e-3, TM 5.132e-3
  480 nm : PM 8.249e-4, SM 8.057e-4, TM 8.847e-4
  1000 nm: PM 3.813e-4, SM 3.780e-4, TM 3.958e-4
Ratios to PM: SM 0.965 / 0.977 / 0.992, TM 1.068 / 1.072 / 1.038 at 200 / 480 / 1000 nm. The ratio is
the same at all radii within noise (6.7-30", 30-100", 100-300", 300-1000", 1000-3609"), as expected from
the source: only cos^2(theta_I) differs. Implied incidence angles: TM smaller than PM, SM larger.
Sum of the three single-mirror cases at 480 nm (2.515e-3) matches the field9 F5 run with
1.16 nm on all three mirrors (F5_s1p16, 2.498e-3).
At 1000 nm, 6.7" is only 13 lambda/D, and part of f(6.7"-r_max) is the edge of PhoSim's (truncated)
diffraction pattern, not roughness; f is larger than (4 pi sigma/lambda)^2 = 2.1e-4 there. Use the
fraction in annuli with r_in >= 30" (column f_annuli_rin_ge_30arcsec) for a cleaner roughness number.
Also at 1000 nm a large part of the scattered light falls beyond r_max (median kick about 780").

Run time: 3 in parallel, 208-232 s per run; the 9 runs took 14:12:44-14:24:01 (11.3 min).


SEED ANOMALY (same as the field9 1e9 anomaly), AND WHICH RUNS ARE USED
----------------------------------------------------------------------
- The first TM 480 nm run (default seed 1000) had f = 3.46e-4, 0.39x the expected value, at all radii
  (the wing shape is unchanged; only the amount is reduced).
- Rerunning it with seed 1000 reproduces 3.4619e-4 exactly, so it is deterministic for the seed.
  Seeds 2001 and 2002 give 8.847e-4 and 8.865e-4.
- All 9 cases were rerun with seed 2001 as a check. 8 agreed with seed 1000 within 2.1%. SM 1000 nm with
  seed 2001 was low (0.71x, again at all radii); seeds 1000, 2002 and 2003 agree (3.780, 3.736, 3.761e-4).
- So some PhoSim random streams lose 30-80% of the microroughness scattering. The cause is not found; it
  acts on the scattering probability, not the kick distribution. Any single run should be checked
  against another seed. (The field9 Step 3 1e8 results all agree with sigma^2 scaling to about 2%, so
  none of them shows this problem.)
- Used in tables/ and fits/: the seed-1000 runs, except TM 480 nm, which uses the seed-2001 run
  (confirmed by seed 2002). The rejected TM 480 seed-1000 image and profile are in rejected/.


OUTPUT FILES
------------
../tables/sb_permirror_<M>_<lam>.csv  (M = PM, SM, TM; lam = 200, 480, 1000)
    30 log annuli 0.5"-3608.955"; r_in, r_out [arcsec], counts, area_arcsec2, sb_frac_per_arcsec2 =
    counts/(area*detected). nan = no 20-um pixel centre in the annulus (innermost annuli).
../tables/permirror_summary.csv  launched, detected, det/launched, f(6.7"-r_max), fractions in annuli with
    r_in >= 30" and >= 100", quadrant counts beyond 100".
../fits/permirror_<M>_<lam>.fits.gz  PhoSim electron images (2100 x 2100, 20 um).
runs_csv/            profile_f9.py output per run; profiles_permirror.json, profile_headers.txt
runs_final.txt       the run list used; runs.txt (first batch), runs_retest.txt (seed checks)
runs_csv_retest/, profiles_retest.json, profile_headers_retest.txt   seed-check profiles
make_permirror_tables.py, scat_mc.py (offline sampler test)


APPENDIX: EVERY RUN (run folders under /home/irlab/Desktop/changgon/phosim/runs/)
First batch (runs.txt, seed 1000):
  permirror_TM_480  20261219_141244_permirror_TM_480_f9pm_permirror_TM_480  exit/elapsed_s 0 208 launched 9.99e+07 seed 1000
  permirror_PM_480  20261219_141244_permirror_PM_480_f9pm_permirror_PM_480  exit/elapsed_s 0 208 launched 9.99e+07 seed 1000
  permirror_SM_480  20261219_141244_permirror_SM_480_f9pm_permirror_SM_480  exit/elapsed_s 0 210 launched 9.99e+07 seed 1000
  permirror_TM_200  20261219_141616_permirror_TM_200_f9pm_permirror_TM_200  exit/elapsed_s 0 227 launched 9.99e+07 seed 1000
  permirror_SM_200  20261219_141615_permirror_SM_200_f9pm_permirror_SM_200  exit/elapsed_s 0 228 launched 9.99e+07 seed 1000
  permirror_PM_200  20261219_141614_permirror_PM_200_f9pm_permirror_PM_200  exit/elapsed_s 0 230 launched 9.99e+07 seed 1000
  permirror_PM_1000  20261219_142006_permirror_PM_1000_f9pm_permirror_PM_1000  exit/elapsed_s 0 229 launched 9.99e+07 seed 1000
  permirror_SM_1000  20261219_142006_permirror_SM_1000_f9pm_permirror_SM_1000  exit/elapsed_s 0 231 launched 9.99e+07 seed 1000
  permirror_TM_1000  20261219_142007_permirror_TM_1000_f9pm_permirror_TM_1000  exit/elapsed_s 0 232 launched 9.99e+07 seed 1000
Seed checks (runs_retest.txt):
  permirror_TM_480_seed2001  20261219_142445_permirror_TM_480_f9pm_permirror_TM_480_seed2001  exit/elapsed_s 0 234 launched 9.99e+07 seed 2001
  permirror_TM_480_rerun1000  20261219_142445_permirror_TM_480_f9pm_permirror_TM_480_rerun1000  exit/elapsed_s 0 235 launched 9.99e+07 seed 1000
  permirror_PM_480_seed2002  20261219_142445_permirror_PM_480_f9pm_permirror_PM_480_seed2002  exit/elapsed_s 0 236 launched 9.99e+07 seed 2002
  permirror_TM_480_seed2002  20261219_142903_permirror_TM_480_f9pm_permirror_TM_480_seed2002  exit/elapsed_s 0 235 launched 9.99e+07 seed 2002
  permirror_SM_480_seed2001  20261219_142903_permirror_SM_480_f9pm_permirror_SM_480_seed2001  exit/elapsed_s 0 236 launched 9.99e+07 seed 2001
  permirror_PM_480_seed2001  20261219_142903_permirror_PM_480_f9pm_permirror_PM_480_seed2001  exit/elapsed_s 0 238 launched 9.99e+07 seed 2001
  permirror_SM_200_seed2001  20261219_143301_permirror_SM_200_f9pm_permirror_SM_200_seed2001  exit/elapsed_s 0 236 launched 9.99e+07 seed 2001
  permirror_PM_200_seed2001  20261219_143301_permirror_PM_200_f9pm_permirror_PM_200_seed2001  exit/elapsed_s 0 237 launched 9.99e+07 seed 2001
  permirror_TM_200_seed2001  20261219_143303_permirror_TM_200_f9pm_permirror_TM_200_seed2001  exit/elapsed_s 0 238 launched 9.99e+07 seed 2001
  permirror_PM_1000_seed2001  20261219_143700_permirror_PM_1000_f9pm_permirror_PM_1000_seed2001  exit/elapsed_s 0 231 launched 9.99e+07 seed 2001
  permirror_SM_1000_seed2001  20261219_143700_permirror_SM_1000_f9pm_permirror_SM_1000_seed2001  exit/elapsed_s 0 233 launched 9.99e+07 seed 2001
  permirror_TM_1000_seed2001  20261219_143703_permirror_TM_1000_f9pm_permirror_TM_1000_seed2001  exit/elapsed_s 0 230 launched 9.99e+07 seed 2001
  permirror_SM_1000_seed2002  20261219_144124_permirror_SM_1000_f9pm_permirror_SM_1000_seed2002  exit/elapsed_s 0 219 launched 9.99e+07 seed 2002
  permirror_SM_1000_seed2003  20261219_144124_permirror_SM_1000_f9pm_permirror_SM_1000_seed2003  exit/elapsed_s 0 220 launched 9.99e+07 seed 2003
Used for the tables (runs_final.txt):
  permirror_PM_480  20261219_141244_permirror_PM_480_f9pm_permirror_PM_480
  permirror_SM_480  20261219_141244_permirror_SM_480_f9pm_permirror_SM_480
  permirror_TM_200  20261219_141616_permirror_TM_200_f9pm_permirror_TM_200
  permirror_SM_200  20261219_141615_permirror_SM_200_f9pm_permirror_SM_200
  permirror_PM_200  20261219_141614_permirror_PM_200_f9pm_permirror_PM_200
  permirror_PM_1000  20261219_142006_permirror_PM_1000_f9pm_permirror_PM_1000
  permirror_SM_1000  20261219_142006_permirror_SM_1000_f9pm_permirror_SM_1000
  permirror_TM_1000  20261219_142007_permirror_TM_1000_f9pm_permirror_TM_1000
  permirror_TM_480  20261219_142445_permirror_TM_480_f9pm_permirror_TM_480_seed2001
