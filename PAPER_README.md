# MESSIER paper (2026): PhoSim inputs

This branch (`messier-paper-2026`) adds every PhoSim input used for the 2026 MESSIER paper simulations on top of the 2023 MESSIER branch (`messier-work-2023-only`). It contains instrument models, command files, source catalogs, SEDs and the analysis/run pipeline scripts. Simulation outputs (FITS images, run folders) are not included.

## PhoSim versions

| Tree | Version | Commit | Used for |
|---|---|---|---|
| phosim_release | v5.6.1 (+ our instrument/command files) | `7a3f37d2` (branch messier-work-2023) | Zemax validation / 9-field PSFs at 600 nm |
| phosim-v6.3 | v6.3.1 (stock, no source changes) | `9aa8767` (tag v6.3.1) | all wing (microroughness) runs, wing480, wing_lam, NGC 5907 core PSF |

Files are laid out as in a PhoSim tree: copy `data/`, `command/` and `examples/` into the PhoSim tree that runs them. `data/sky/` holds the SEDs; catalogs refer to them as `../sky/<sed>`.

## Master optical model

`data/CK_messier_XYpol_3mirror_v0.5_6thorder/` together with `command/CK_messier_3mirror_6thorder` (already on `messier-work-2023-only`). Converted from `tools/LAF-TMS_D400_F3__b_6th_order_Test_no_focus_optimization_ChangeAperture.zmx` (Zemax prescription report dated 2022-12-13). D = 400 mm, f = 1200 mm (measured image scale 0.17189 arcsec/micron).

The freeform mirror shapes are the `ipoly <surface> <term> <coeff>` lines in the command file, not in `optics_0.txt`:
- surface 1 = PM, 2 = SM, 3 = TM (numbered as in optics_0.txt; pupil1 = 0);
- term j is the monomial x^(j div 7) y^(j mod 7) (NPOLY = 49);
- x and y are normalised by that surface's outer radius in optics_0.txt (PhoSim: perturbation.rmax = outerRadius, telescopesetup.cpp; polys() in raytrace.cpp).

All paper command files carry the same 144 ipoly lines, except `CK_messier_3mirror_6thorder_Bprime_rescaled`, whose coefficients are rescaled for the B' outer radii (shape unchanged).

## Run families

Paths below are relative to this repository. "As run" commands were issued from the top of the PhoSim tree by `pipeline/run_phosim.sh`. The wrapper always passed a copy of the command file with `eventfile 0` in place of `eventfile 1` (no photon event file), plus `-o <run>/output -w <run>/work`. It made no other changes.

### 1. Zemax validation / 9-field PSFs, 600 nm (PhoSim v5.6.1)

- Instruments: `data/CK_messier_XYpol_3mirror_v0.5_6thorder_9field_<set>_F1..F9`
  - `A`: original outer radii (PM 211.23, SM 94.64, TM 133.87, Det 49.716 mm); image surface slid in-plane per field
  - `B0`, `B`: intermediate tests
  - `Bp` (B'): final, presentation semi-diameters PM 260.2231, SM 92.3970, TM 188.8015, Det 100 mm, with ipoly rescaled
  - `cal`, `Cp*`, `Cm*`, `t5*`, `orient`, `diag`: calibration/diagnostic sets
- Commands:
  - A: `command/CK_messier_3mirror_6thorder`
  - B': `command/paper/CK_messier_3mirror_6thorder_Bprime_rescaled`
- Catalogs: `examples/star_CK_9field_F1..F9` (`../sky/sed_flat.txt`, band 0.599-0.601 um from optics header)
- As run (example, field F5):
  - `./phosim examples/star_CK_9field_F5 -c command/CK_messier_3mirror_6thorder -i CK_messier_XYpol_3mirror_v0.5_6thorder_9field_A_F5`
  - `./phosim examples/star_CK_9field_F5 -c command/paper/CK_messier_3mirror_6thorder_Bprime_rescaled -i CK_messier_XYpol_3mirror_v0.5_6thorder_9field_Bp_F5`
- Driver: `pipeline/field_pass.py` (see `pipeline/fields/run_Bprime.sh`); results in `pipeline/fields/*.json`, `pipeline/fields/REPORT_9field_600nm.txt`.

### 2. 600 nm wing runs (PhoSim v6.3.1)

- Instruments:
  - `data/CK_messier_XYpol_3mirror_v0.5_6thorder_F5_wing_s0`: sigma = 0
  - `data/CK_messier_XYpol_3mirror_v0.5_6thorder_F5_wing_s1nm`: sigma = 1 nm, B = 0.046 m, C = 3.1 on PM/SM/TM
- Command: `command/CK_messier_3mirror_6thorder_v63_wing` (diffractionmode 1, microroughness 1)
- Catalog: `examples/star_CK_F5_wing_vt4000000` (on-axis F5, `../sky/sed_mono600.txt`)
- As run:
  - `./phosim examples/star_CK_F5_wing_vt4000000 -c command/CK_messier_3mirror_6thorder_v63_wing -i CK_messier_XYpol_3mirror_v0.5_6thorder_F5_wing_s0`
- Analysis: `pipeline/wing_profile.py`, `pipeline/fields/wing_profile_F5_600nm.json`.

### 3. wing480: 480 nm wing runs, Sets A and B (PhoSim v6.3.1)

- Instruments: `data/paper_inst/wing480/<name>`. The rough_*.txt values are sigma [m], B [m], C, on PM | SM | TM:

| Instrument | PM | SM | TM |
|---|---|---|---|
| w480_s0 | 0 | 0 | 0 |
| w480_R1 | 0.58e-9, 0.001, 1.3 | same | same |
| w480_R2 | 1.16e-9, 0.001, 1.3 | same | same |
| w480_R3 | 2.32e-9, 0.001, 1.3 | same | same |
| w480_R4 | 5.79e-9, 0.001, 1.3 | same | same |
| w480_R4M1 | 5.79e-9, 0.001, 1.3 | 0 | 0 |
| w480_W | 1.0e-9, 0.046, 3.1 | same | same |

- Commands:
  - Set A: `command/paper/cmd_wing480_dm0` (diffractionmode 0)
  - Set B: `command/paper/cmd_wing480_dm1` (diffractionmode 1)
  - Both have microroughness 1.
- Catalog: `examples/star_CK_F5_mono480_vt2p75M` (`../sky/sed_mono480.txt`, vistime 2.75e6, ~1e8 photons)
- As run (instrument given by absolute path to the folder):
  - `./phosim <path>/examples/star_CK_F5_mono480_vt2p75M -c <cmd_wing480_dm1 with eventfile 0> -i <abs path>/data/paper_inst/wing480/w480_R2`
- Analysis: `pipeline/wing480/profile480.py`; run list `pipeline/wing480/runlist.txt`.

### 4. wing_lam: 200 nm and 1000 nm (PhoSim v6.3.1)

- Instruments: `data/paper_inst/wing_lam/wL200_R1..R4` and `wL1000_R1..R4`
  - copies of w480_R1..R4 with optics band `0.199 0.201 0.2` or `0.999 1.001 1.0`
  - rough files are the same as w480_R1..R4
- Command: `command/paper/cmd_wing_lam_dm1` (identical to cmd_wing480_dm1)
- Catalogs: `examples/star_CK_F5_mono200`, `examples/star_CK_F5_mono1000` (vistime 2.75e6; `../sky/sed_mono200.txt`, `../sky/sed_mono1000.txt`)
- As run:
  - `./phosim <path>/examples/star_CK_F5_mono200 -c <cmd_wing_lam_dm1 with eventfile 0> -i <abs path>/data/paper_inst/wing_lam/wL200_R1`
- Analysis: `pipeline/wing_lam/profile_lam.py`; run list `pipeline/wing_lam/runlist.txt`.

### 5. NGC 5907 core PSF, 480 nm (PhoSim v6.3.1)

- Instrument: `data/CK_messier_XYpol_3mirror_v0.5_6thorder_F5_wing_s0_480` (chip 2048 x 2048 at 2 micron)
- Command: `command/CK_messier_3mirror_6thorder_v63_wing_mr0` (microroughness 0)
- Catalog: `examples/star_CK_F5_mono480_vt550k`
- As run:
  - `./phosim examples/star_CK_F5_mono480_vt550k -c command/CK_messier_3mirror_6thorder_v63_wing_mr0 -i CK_messier_XYpol_3mirror_v0.5_6thorder_F5_wing_s0_480`
- Hybrid model: `pipeline/ngc5907/ngc5907_hybrid.py` (summary `pipeline/ngc5907/out_g480/ngc5907_hybrid_g480.json`). The core PSF stamp and image outputs are not included.

## Differences of the paper instruments from the master model

**optics_0.txt header**
- Master: `optics none 0.9 1.1 1.0 171.8875 1 1 0`
- Paper copies: band set per run (0.599-0.601, 0.479-0.481, 0.199-0.201 or 0.999-1.001 um), field 5 = `10.0`
- Field 5 is PhoSim's plate scale (micron/deg). Neither value is the real one (about 20944 micron/deg). As far as checked, v6.3.1 uses it for WCS, background and saturation bookkeeping, not in the ray trace. Image scales were measured from the images.

**optics_0.txt surfaces**
- Wing, wing480, wing_lam and NGC core copies: PM/SM/TM coating column `none` changed to `rough_PM.txt`, `rough_SM.txt`, `rough_TM.txt`. These are scattering-only coating files with a line `scattering <sigma m> <B m> <C>` and no reflectance table, so throughput is unchanged.
- B' copies: outer radii changed, as listed above.
- Otherwise identical; whitespace was converted to tabs.

**perturbation.txt** (all copies; the 9-field sets also differ per field)
- Image surface shifted:
  - imagey -596.2143653 -> -596.2149796806
  - imagez -25.90176487 -> -25.9018690414
  - new line imagex 0.0001587165
- Mirror positions and tilts unchanged; LF instead of CRLF line endings.

**Detector (focalplanelayout.txt / segmentation.txt)**
- Master: 2048 x 2048 at 0.193671875 micron (segmentation 1024 x 1024)
- 9-field: 1024 x 1024 at 0.193671875 micron
- wing480 / wing_lam: 1400 x 1400 at 10 micron
- 600 nm wing (`F5_wing_s0`, `F5_wing_s1nm`) and NGC core (`F5_wing_s0_480`): 2048 x 2048 at 2 micron

**Command files**
- v6.3 command files drop the `pixelsize` line, so the pixel size comes from focalplanelayout.txt.
- The wing commands add `microroughness 1`. The comment above that line in the wing files says "switch off", but the value used is 1 and the comment is wrong.
- The s0 cases (`F5_wing_s0`, `w480_s0`) therefore have no roughness scattering because sigma = 0 in rough_*.txt, not because the switch is off. Only the NGC core command (`..._v63_wing_mr0`) uses `microroughness 0`.
- diffractionmode 1 throughout, except wing480 Set A (`cmd_wing480_dm0`).

## Not included

- `runs/` (simulation output folders, ~1.6 GB), FITS/npz/npy outputs and figures
- `pipeline/wing480/runs_csv`, `pipeline/wing_lam/runs_csv` and combined tables
- Scripts contain absolute paths of the original machine; adjust them before reuse.
