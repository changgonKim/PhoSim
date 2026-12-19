#!/usr/bin/env python3
"""NGC 5907 seed check on the roughness EXCESS (supersedes the plain-S flag in check_combine.py check).
For the 20 brightest catalog stars at least 320" from the chip edges:
  annulus 20"-300" around them, with every catalog star (g < 19) masked within 15" and the galaxy (|dx|,|dy| < 600") masked;
  E = (annulus counts - smooth-case mean annulus counts) / core counts (within 10" of the 20 stars).
Each sub-run's E is compared with the median E of the other sub-runs of its case; flag if |rel| > 5% and > 3 sigma,
sigma = sqrt(annulus counts)/core counts (Poisson).  Writes seedcheck_excess.csv."""
import csv, json, sys, glob, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
H = "/home/irlab/Desktop/changgon/phosim/pipeline/ngc5907_phosim"; PAS = 20 * 0.17189
cw = json.load(open(f"{H}/logs/wcs_test1e7.json")); w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
w.wcs.crval = cw["crval"]; w.wcs.crpix = cw["crpix"]; w.wcs.cd = np.array(cw["cd"])
rej = set(l.split()[0] for l in open(f"{H}/rejected.txt")) if len(sys.argv) < 2 else set()
st = list(csv.DictReader(l for l in open(f"{H}/scene/stars_gaia_dr3.csv") if not l.startswith("#")))
g = np.array([float(r["g"]) for r in st]); x, y = w.world_to_pixel_values(np.array([float(r["ra"]) for r in st]), np.array([float(r["dec"]) for r in st]))
ny, nx = cw["ny"], cw["nx"]; m = 320 / PAS
ok = (x > m) & (x < nx - 1 - m) & (y > m) & (y < ny - 1 - m); idx = np.where(ok)[0][np.argsort(g[ok])[:20]]
yy, xx = np.indices((ny, nx)); core = np.zeros((ny, nx), bool); ann = np.zeros((ny, nx), bool); msk = np.zeros((ny, nx), bool)
for i in idx:
    r = np.hypot(xx - x[i], yy - y[i]) * PAS; core |= r < 10; ann |= (r >= 20) & (r < 300)
R = 15 / PAS
for i in np.where(g < 19)[0]:
    if -R < x[i] < nx + R and -R < y[i] < ny + R:
        x0, x1 = int(max(0, x[i] - R - 1)), int(min(nx, x[i] + R + 2)); y0, y1 = int(max(0, y[i] - R - 1)), int(min(ny, y[i] + R + 2))
        msk[y0:y1, x0:x1] |= np.hypot(xx[y0:y1, x0:x1] - x[i], yy[y0:y1, x0:x1] - y[i]) < R
gx, gy = w.world_to_pixel_values(228.9740, 56.3288); G = 600 / PAS
msk |= (abs(xx - gx) < G) & (abs(yy - gy) < G)
ann &= ~core & ~msk
runs = [l.split() for l in open(f"{H}/runs.txt") if len(l.split()) == 3]
res = {}
for n, rd, inst in runs:
    d = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float); res[n] = (d[ann].sum(), d[core].sum())
sm = [n for n, _, _ in runs if n.startswith("ngc_smooth_") and n not in rej]
a0 = np.mean([res[n][0] / res[n][1] for n in sm])
rows = ["subrun,case,annulus_counts,core_counts,E,E_median_others,rel_diff,sigma_rel,flag"]; fl = []
print(f"annulus pixels {ann.sum()}, smooth mean annulus/core {a0:.4e}")
for c in ("s0p1", "s0p5", "s1p0", "s2p0"):
    ns = [n for n, _, _ in runs if n.startswith(f"ngc_{c}_seed") and n not in rej]
    E = {n: res[n][0] / res[n][1] - a0 for n in ns}
    for n in ns:
        Eo = np.median([E[o] for o in ns if o != n]); rel = E[n] / Eo - 1; sg = np.sqrt(res[n][0]) / res[n][1] / Eo
        f = abs(rel) > 0.05 and abs(rel) > 3 * sg
        if f: fl.append(n)
        rows.append(f"{n},{c},{res[n][0]:.0f},{res[n][1]:.0f},{E[n]:.5e},{Eo:.5e},{rel:+.4f},{sg:.4f},{'FLAG' if f else ''}")
    Ev = np.array(list(E.values())); print(c, f"E median {np.median(Ev):.4e}, mean {Ev.mean():.4e}, per-run sigma {sg:.3f} (rel), rms rel {Ev.std()/np.median(Ev):.3f}")
open(f"{H}/seedcheck_excess.csv", "w").write("\n".join(rows) + "\n")
print("FLAGGED:", " ".join(fl) if fl else "none")
for r in rows[1:]:
    if r.endswith("FLAG"): print(r)
