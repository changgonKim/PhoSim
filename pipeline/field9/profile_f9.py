#!/usr/bin/env python3
"""Radial profiles for the field9 runs (copy of wing480/profile480.py, same annuli method).

Usage: profile_f9.py RUNLIST [--pix-um 20] [--scale 0.17189] [--nbins 30] [--rmin 0.5] [--rmax R]
RUNLIST lines: "<label> <run_dir> <inst_dir>".  Per run: centroid (flux-weighted, 30 px around the
peak), 30 log annuli rmin..r_max (r_max = smallest fully-on-chip radius over all runs unless --rmax),
pixel-centre assignment, area = N(pixel centres) x pixel area.  Writes runs_csv/<label>.csv.
Extra (field9): centroid in mm (Zemax frame) = -(a + dx*pix, b + dy*pix) from the inst's field9_meta.json;
scattered fraction 6.7"-r_max; counts beyond 100" (to r_max) in 4 quadrants (Zemax frame:
Q++ = +X+Y, Q-+ = -X+Y, Q-- , Q+-; PhoSim image is rotated 180 deg w.r.t. Zemax).
Plate scale: measured f = 1200 mm -> 0.17189 arcsec/um.
"""
import argparse, glob, json, os, re
import numpy as np
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument("runlist"); ap.add_argument("--pix-um", type=float, default=20.0)
ap.add_argument("--scale", type=float, default=0.17189); ap.add_argument("--nbins", type=int, default=30)
ap.add_argument("--rmin", type=float, default=0.5); ap.add_argument("--rmax", type=float)
ap.add_argument("--outdir", default="runs_csv"); ap.add_argument("--json")
a = ap.parse_args()
pas = a.pix_um * a.scale
os.makedirs(a.outdir, exist_ok=True)
runs = [l.split() for l in open(a.runlist) if l.strip() and not l.startswith("#")]
res = {}


def centroid(d):
    py, px = np.unravel_index(d.argmax(), d.shape); yy, xx = np.indices(d.shape)
    m = (xx - px) ** 2 + (yy - py) ** 2 <= 30 ** 2
    return (d * xx)[m].sum() / d[m].sum(), (d * yy)[m].sum() / d[m].sum()


def image(rd):
    return fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float)


RMAX = 1e30
for lab, rd, inst in runs:
    d0 = image(rd); c0x, c0y = centroid(d0)
    RMAX = min(RMAX, min(c0x + 0.5, c0y + 0.5, d0.shape[1] - 0.5 - c0x, d0.shape[0] - 0.5 - c0y) * pas)
if a.rmax: RMAX = a.rmax
for lab, rd, inst in runs:
    d = image(rd); ny, nx = d.shape
    log = open(rd + "/run.log").read()
    launched = float(re.search(r"^Photons:\s*([0-9.eE+]+)", log, re.M).group(1))
    dm = int(re.search(r"\[diffractionmode\][^:]*:\s*(\d+)", log).group(1))
    lam_um = float(open(f"{inst}/optics_0.txt").readline().split()[4])
    sc = {m: [l.split()[1:4] for l in open(f"{inst}/rough_{m}.txt") if l.startswith("scattering ")][0]
          for m in ("PM", "SM", "TM")}
    meta = json.load(open(f"{inst}/field9_meta.json"))
    yy, xx = np.indices(d.shape)
    cx, cy = centroid(d)
    pmm = meta["pix"] / 1000.0
    Xmm = -(meta["a"] + (cx - (nx - 1) / 2) * pmm); Ymm = -(meta["b"] + (cy - (ny - 1) / 2) * pmm)
    edges = np.logspace(np.log10(a.rmin), np.log10(RMAX), a.nbins + 1)
    r = np.hypot(xx - cx, yy - cy) * pas
    idx = np.digitize(r.ravel(), edges) - 1; ok = (idx >= 0) & (idx < a.nbins)
    cnt = np.bincount(idx[ok], weights=d.ravel()[ok], minlength=a.nbins)
    npx = np.bincount(idx[ok], minlength=a.nbins); area = npx * pas ** 2
    f67 = d[(r >= 6.7) & (r < RMAX)].sum() / d.sum()
    # quadrants beyond 100" in Zemax frame: Zemax +X = -x_pix, +Y = -y_pix
    zx, zy = -(xx - cx), -(yy - cy); far = (r >= 100) & (r < RMAX)
    q = {"Q++": d[far & (zx > 0) & (zy > 0)].sum(), "Q-+": d[far & (zx < 0) & (zy > 0)].sum(),
         "Q--": d[far & (zx < 0) & (zy < 0)].sum(), "Q+-": d[far & (zx > 0) & (zy < 0)].sum()}
    with open(f"{a.outdir}/{lab}.csv", "w") as fh:
        fh.write(f"# {lab}: run {rd}\n# field {meta['field']} (X,Y) = {tuple(meta['xy_deg'])} deg; lambda {lam_um*1000:.0f} nm; "
                 f"launched {launched:.4g}, detected {d.sum():.6g}, diffractionmode {dm}, "
                 f"scattering PM {' '.join(sc['PM'])} | SM {' '.join(sc['SM'])} | TM {' '.join(sc['TM'])} (sigma m, B m, C)\n"
                 f"# centroid (0-based px) {cx:.3f} {cy:.3f}; focal-plane centroid (Zemax frame) {Xmm:.5f} {Ymm:.5f} mm; "
                 f"pixel {a.pix_um} um = {pas:.4f} arcsec (0.17189 arcsec/um, f=1200 mm); r_max {RMAX:.2f} arcsec; "
                 f"area = N(pixel centres in annulus) x pixel area\n"
                 f"# fraction 6.7-r_max {f67:.5e}; counts r>100\" by Zemax quadrant: "
                 + ", ".join(f"{k} {v:.0f}" for k, v in q.items()) + "\n")
        fh.write("r_in,r_out,counts,area_arcsec2\n")
        for i in range(a.nbins):
            fh.write(f"{edges[i]:.4f},{edges[i+1]:.4f},{cnt[i]:.1f},{area[i]:.4f}\n")
    res[lab] = dict(field=meta["field"], xy=meta["xy_deg"], sigma=float(sc["PM"][0]), lam=lam_um, launched=launched,
                    detected=float(d.sum()), dm=dm, cx=cx, cy=cy, Xmm=Xmm, Ymm=Ymm, rmax=RMAX, f67=f67, quad=q,
                    edges=edges.tolist(), cnt=cnt.tolist(), area=area.tolist(), run=rd)
if a.json:
    json.dump(res, open(a.json, "w"), indent=1)

print("RUN HEADERS")
for lab, v in res.items():
    qs = np.array(list(v["quad"].values())); qm = qs.mean()
    print(f"{lab}: field F{v['field']} (X,Y)=({v['xy'][0]:+.2f},{v['xy'][1]:+.2f}) deg; sigma {v['sigma']:.4g} m; "
          f"launched {v['launched']:.4g}, detected {v['detected']:.6g}; centroid {v['Xmm']:.5f}, {v['Ymm']:.5f} mm; "
          f"f(6.7-{v['rmax']:.0f}\") {v['f67']:.4e}; quadrants r>100\" / mean: "
          + " ".join(f"{k} {x/qm:.3f}" for k, x in zip(v["quad"], qs)) + f"  (Poisson 1/sqrt(N_q) {1/np.sqrt(max(qm,1)):.3f})")
