# David's request for microroughness MESSIER

This branch holds the MESSIER input files that PhoSim v6.3.1 (stock, tag v6.3.1, commit 9aa8767) needs to
run David's microroughness simulations:

- **[3] 9-field PSF:** fields F1-F9, the same roughness on PM, SM and TM, 480 nm.
- **[1] Per-mirror:** field F5, roughness on PM only, SM only or TM only, at 200, 480 and 1000 nm.

There is no PhoSim source or stock data here, and no results. The results are on branch
`messier-field9-results` (`pipeline/field9/`). The folders follow a PhoSim install's layout: copy them
into the top of a built PhoSim v6.3.1 tree.

```bash
cp -r data/messier  <phosim>/data/
cp data/sky/sed_mono*.txt  <phosim>/data/sky/
cp -r command/messier  <phosim>/command/
cp -r examples/messier  <phosim>/examples/
```

## Folders

### `data/messier/<instrument>/` (45 instrument folders)

- **9-field runs:** `F<f>_s<tag>`, with f = 1-9 and tag = 2p32, 1p16, 0p58, 0p116 (36 folders).
- **Per-mirror runs:** `permirror_<PM|SM|TM>_<200|480|1000>` (9 folders).

Each folder contains:

- `optics_0.txt`:
  - pupil1 has a 300 mm radius, and the SM is the aperture stop.
  - Mirror radii: PM 260.2490818684 mm, SM 92.3969836618 mm, TM 188.8203544688 mm, Det 100 mm.
  - Each mirror's coating column points to its `rough_*.txt` file.
  - The wavelength band is in the header: 479-481 nm, or 199-201 / 999-1001 nm for the per-mirror
    200 / 1000 nm folders.
- `rough_PM.txt`, `rough_SM.txt`, `rough_TM.txt`: `scattering <sigma_tot [m]> <B [m]> <C>`.
  A smooth mirror has `scattering 0.0 0.001 1.3`.
- `perturbation.txt`: the mirror positions and tilts. The image surface is slid in its own plane so the
  star falls on the chip centre; this is the only difference between fields.
- `structure.txt` (the line `pupilscreen`) and `pupilscreen.fits`: a 400 mm pupil for the diffraction
  kick, so the diffraction size does not follow the enlarged pupil1. The pupilscreen.fits is the same
  in every folder.
- `focalplanelayout.txt`, `segmentation.txt`, `sensor.txt`: one 2100 x 2100 chip of 20 um pixels.

No location or tracking files were used; PhoSim ran with its defaults.

### `data/sky/`

`sed_mono480.txt`, `sed_mono200.txt`, `sed_mono1000.txt`: monochromatic SEDs. The catalogs refer to
them as `../sky/<file>`.

### `command/messier/`

- `cmd_field9_stopD`: the command file for every 9-field and per-mirror run, exactly as PhoSim read it:
  - the freeform `ipoly` coefficients, rescaled for the radii above;
  - diffractionmode 1 and microroughness 1;
  - atmosphere, background, detector, coating and contamination off;
  - `eventfile 0`. The pipeline copy had `eventfile 1`, and the run wrapper switched it to 0.
- `cmd_diag_stopD_PM`, `cmd_diag_stopD_huge`: variants used only for the aperture diagnostics (PM
  enlarged to 320 mm; or PM 320 / TM 240 mm), with `ipoly` rescaled to match. Their diagnostic
  instrument folders are not included.

### `examples/messier/` (139 one-star catalogs)

| Catalog | Runs |
|---|---|
| `F<f>_s2p32`, `F<f>_s1p16`, `F<f>_s0p58` | 9-field; vistime 1375000, i.e. 1e8 launched photons (9.99e7 in PhoSim's count) |
| `F<f>_s0p116_seed2001` ... `_seed2010` | 9-field at 0.116 nm: 10 runs of 1e8 per field, with the seed set by a `seed` line; their images were summed |
| `permirror_<M>_<lambda>` | per-mirror, 1e8 photons, default seed (1000) |
| `permirror_*_seed<k>` | per-mirror second-seed checks |

## Roughness convention

- sigma_band is the rms over spatial frequencies 1-500 /mm. PhoSim gets sigma_tot = 1.158 x sigma_band,
  with B = 1 mm and C = 1.3.
- 9-field tags (sigma_tot rounded to 3 digits):

| sigma_band | sigma_tot | tag |
|---|---|---|
| 2 nm | 2.32 nm | 2p32 |
| 1 nm | 1.16 nm | 1p16 |
| 0.5 nm | 0.58 nm | 0p58 |
| 0.1 nm | 0.116 nm | 0p116 |

- Per-mirror: sigma_tot = 1.158 nm (sigma_band 1 nm) on one mirror.

## Example commands

Run from the top of the PhoSim v6.3.1 tree, after copying the folders in.

F5, sigma_band 1 nm (sigma_tot 1.16 nm on all three mirrors), 480 nm, 1e8 photons:

```bash
./phosim examples/messier/F5_s1p16 -c command/messier/cmd_field9_stopD -i messier/F5_s1p16 -o output -w work
```

Per-mirror, PM only (sigma_tot 1.158 nm on PM; SM and TM smooth), F5, 480 nm, 1e8 photons:

```bash
./phosim examples/messier/permirror_PM_480 -c command/messier/cmd_field9_stopD -i messier/permirror_PM_480 -o output -w work
```

- The image is `output/<instrument>_e_9999_f0_chip_E000.fits.gz`.
- For a quick test, lower `vistime` in a copy of the catalog: 13750 gives 1e6 photons.
- Both commands were tested with 1e6 photons against stock v6.3.1:
  - exit 0;
  - detected/launched 0.351 and 0.352;
  - fraction of light at 6.7-3609 arcsec: 2.46e-3 and 7.7e-4, against 2.50e-3 and 8.25e-4 from the
    1e8-photon runs.

## Notes

- Some PhoSim random streams lose 30-80% of the roughness scattering, at all radii and reproducibly for
  a given seed. Check any single run with a second seed: add a line `seed <k>` at the top of the catalog.
- PhoSim applies the roughness kick to the photon's sky direction before the ray trace. So in PhoSim the
  per-mirror wings have the same shape and differ only in amplitude, through each mirror's incidence
  angle.
- PhoSim's diffraction stops at about 3 arcsec at 480 nm. Beyond 6.7 arcsec, the wing is roughness
  scattering only.
