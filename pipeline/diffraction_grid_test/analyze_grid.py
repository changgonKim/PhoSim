#!/usr/bin/env python3
"""Compare the 600 nm option-D PSFs made with the 1x (existing), 2x and 4x pupil screens (seed 1000, 7.10e6 launched each).
- psfmetrics.py (FWHM X/Y, EE50/80/90);
- X profile through the centroid row (mean of the 3 rows around it, both sides folded) and the azimuthal profile, in 1 um bins,
  normalised to the total counts; ratio to the 1x run and to the ideal Airy pattern (f/3.0, 600 nm), for 2-30 um;
- outermost radius with light (last 1 um bin with >= 5 counts in the azimuthal profile), fraction of light beyond 15 um;
- lattice check for 4x (kick step 0.225 um vs 0.1937 um pixels): rms of the pixel-to-pixel residual about a smooth
  azimuthal model at 3-10 um, compared with Poisson.
Copies the new images to ../validation_stopD/phosim_psf_600nm_scr2x.fits.gz / _scr4x.fits.gz. Writes analyze_grid.txt/.json."""
import glob, json, shutil, sys
import numpy as np
from astropy.io import fits
from scipy.special import j1
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline"); from psfmetrics import metrics
T = "/home/irlab/Desktop/changgon/phosim/pipeline/diffraction_grid_test"; V = "/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD"
PX = 0.193671875; LD = 1.8
runs = dict(l.split() for l in open(f"{T}/runs.txt"))
src = {"1x": dict(l.split() for l in open(f"{V}/runs.txt"))["val600_seed1000"], "2x": runs["scr2x"], "4x": runs["scr4x"]}
def airy_pix(r_um):  # Airy intensity per pixel, normalised to total 1
    v = np.pi * np.maximum(r_um, 1e-9) / LD; return (2 * j1(v) / v) ** 2 * np.pi / 4 * (PX / LD) ** 2
res = {}; L = []
bins = np.arange(0, 31, 1.0)
for k, rd in src.items():
    f = glob.glob(rd + "/output/*_e_*.fits.gz")[0]; d = fits.getdata(f).astype(float); tot = d.sum()
    if k != "1x": shutil.copy(f, f"{V}/phosim_psf_600nm_scr{k}.fits.gz")
    m = metrics(d); cx, cy = m["cx"], m["cy"]
    yy, xx = np.indices(d.shape); r = np.hypot(xx - cx, yy - cy) * PX
    az = np.array([d[(r >= a) & (r < a + 1)].sum() / ((r >= a) & (r < a + 1)).sum() for a in bins[:-1]]) / tot
    azc = np.array([d[(r >= a) & (r < a + 1)].sum() for a in bins[:-1]])
    iy = int(round(cy)); band = d[iy - 1:iy + 2].mean(0); xr = np.abs(np.arange(d.shape[1]) - cx) * PX
    xp = np.array([band[(xr >= a) & (xr < a + 1)].mean() for a in bins[:-1]]) / tot
    ar = np.array([airy_pix(np.linspace(a, a + 1, 50)).mean() for a in bins[:-1]])
    lit = bins[:-1][azc >= 5]; outer = float(lit.max() + 1) if len(lit) else 0.0
    beyond15 = d[r > 15].sum() / tot
    # lattice check: residual about azimuthal model in 0.05 um rings, 3-10 um
    rb = np.floor(r / 0.05).astype(int); mean_r = np.bincount(rb.ravel(), d.ravel()) / np.maximum(np.bincount(rb.ravel()), 1)
    model = mean_r[rb]; sel = (r > 3) & (r < 10) & (model > 0)
    chi = np.sqrt((((d - model) ** 2)[sel] / model[sel]).mean())
    res[k] = dict(run=rd, total=tot, peak=d.max(), **{q: m[q] for q in ("cx", "cy", "fwhm_x", "fwhm_y", "ee50", "ee80", "ee90")},
                  az=az.tolist(), xprof=xp.tolist(), airy=ar.tolist(), outer_um=outer, frac_beyond_15um=beyond15, rms_over_poisson_3_10um=chi)
L.append("metric (um)        " + "".join(f"{k:>10s}" for k in res))
for q in ("fwhm_x", "fwhm_y", "ee50", "ee80", "ee90"):
    L.append(f"{q:18s} " + "".join(f"{res[k][q]*PX:10.3f}" for k in res))
L.append("peak               " + "".join(f"{res[k]['peak']:10.0f}" for k in res))
L.append("total              " + "".join(f"{res[k]['total']:10.0f}" for k in res))
L.append("outer radius (um)  " + "".join(f"{res[k]['outer_um']:10.0f}" for k in res))
L.append("frac beyond 15 um  " + "".join(f"{res[k]['frac_beyond_15um']:10.2e}" for k in res))
L.append("pixel rms/Poisson  " + "".join(f"{res[k]['rms_over_poisson_3_10um']:10.3f}" for k in res) + "   (3-10 um, about the azimuthal mean)")
L.append("")
L.append("X profile (centroid row +-1, folded), fraction of total per pixel; ratios to the 1x run and to ideal Airy")
L.append(" r[um]    1x        2x        4x      2x/1x  4x/1x   1x/Airy 2x/Airy 4x/Airy")
for i, a in enumerate(bins[:-1]):
    if a < 2: continue
    x1, x2, x4 = (res[k]["xprof"][i] for k in res); A = res["1x"]["airy"][i]
    rt = lambda u, v: f"{u/v:7.2f}" if v > 0 else "    inf" if u > 0 else "      -"
    L.append(f" {a:2.0f}-{a+1:2.0f} {x1:9.2e} {x2:9.2e} {x4:9.2e} {rt(x2,x1)} {rt(x4,x1)}  {rt(x1,A)} {rt(x2,A)} {rt(x4,A)}")
L.append("")
L.append("Azimuthal profile, fraction of total per pixel; ratios")
L.append(" r[um]    1x        2x        4x      2x/1x  4x/1x   1x/Airy 2x/Airy 4x/Airy")
for i, a in enumerate(bins[:-1]):
    if a < 2: continue
    x1, x2, x4 = (res[k]["az"][i] for k in res); A = res["1x"]["airy"][i]
    rt = lambda u, v: f"{u/v:7.2f}" if v > 0 else "    inf" if u > 0 else "      -"
    L.append(f" {a:2.0f}-{a+1:2.0f} {x1:9.2e} {x2:9.2e} {x4:9.2e} {rt(x2,x1)} {rt(x4,x1)}  {rt(x1,A)} {rt(x2,A)} {rt(x4,A)}")
open(f"{T}/analyze_grid.txt", "w").write("\n".join(L) + "\n"); json.dump(res, open(f"{T}/analyze_grid.json", "w"))
print("\n".join(L))
