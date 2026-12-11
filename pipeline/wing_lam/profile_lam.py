#!/usr/bin/env python3
"""Radial profiles for the PhoSim wing runs (copy of wing480/profile480.py + --rmax, wavelength in header).

Usage: profile480.py RUNLIST [--pix-um 10] [--scale 0.17189] [--nbins 30] [--rmin 0.5]
RUNLIST lines: "<label> <run_dir>".  For each run: centroid (flux-weighted, 30 px around
the peak), 30 log-spaced annuli from rmin to the largest radius fully on the chip
(centroid to nearest chip edge), pixel-centre assignment.  area_arcsec2 = number of pixels
whose centres fall in the annulus x pixel area (so counts/area is exact; annuli smaller than
a pixel can be empty).  Writes runs_csv/<label>.csv and prints a combined table.
Plate scale: measured f = 1200 mm -> 0.17189 arcsec/um.
"""
import argparse, glob, os, re
import numpy as np
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument("runlist"); ap.add_argument("--pix-um", type=float, default=10.0)
ap.add_argument("--scale", type=float, default=0.17189); ap.add_argument("--nbins", type=int, default=30)
ap.add_argument("--rmin", type=float, default=0.5); ap.add_argument("--outdir", default="runs_csv")
ap.add_argument("--rmax", type=float, help="fixed outer radius [arcsec] (default: common fully-on-chip radius)")
a = ap.parse_args()
pas = a.pix_um * a.scale
os.makedirs(a.outdir, exist_ok=True)
runs = [l.split() for l in open(a.runlist) if l.strip()]
res = {}


def centroid(d):
    py, px = np.unravel_index(d.argmax(), d.shape); yy, xx = np.indices(d.shape)
    m = (xx - px) ** 2 + (yy - py) ** 2 <= 30 ** 2
    return (d * xx)[m].sum() / d[m].sum(), (d * yy)[m].sum() / d[m].sum()


# common outer radius = smallest "fully on chip" radius over all runs, so annuli are identical
RMAX = 1e30
for lab, rd in runs:
    d0 = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float); c0x, c0y = centroid(d0)
    RMAX = min(RMAX, min(c0x + 0.5, c0y + 0.5, d0.shape[1] - 0.5 - c0x, d0.shape[0] - 0.5 - c0y) * pas)
if a.rmax: RMAX = a.rmax
for lab, rd in runs:
    f = glob.glob(rd + "/output/*_e_*.fits.gz")[0]
    d = fits.getdata(f).astype(float); ny, nx = d.shape
    log = open(rd + "/run.log").read()
    launched = float(re.search(r"^Photons:\s*([0-9.eE+]+)", log, re.M).group(1))
    dm = int(re.search(r"\[diffractionmode\][^:]*:\s*(\d+)", log).group(1))
    inst = re.search(r"\[instrdir\][^:]*:\s*(\S+)", log).group(1)
    lam_um = float(open(f"{inst}/optics_0.txt").readline().split()[4])
    sc = {m: [l.split()[1:4] for l in open(f"{inst}/rough_{m}.txt") if l.startswith("scattering ")][0]
          for m in ("PM", "SM", "TM")}
    yy, xx = np.indices(d.shape)
    cx, cy = centroid(d)
    rmax = RMAX
    edges = np.logspace(np.log10(a.rmin), np.log10(rmax), a.nbins + 1)
    r = np.hypot(xx - cx, yy - cy) * pas
    idx = np.digitize(r.ravel(), edges) - 1; ok = (idx >= 0) & (idx < a.nbins)
    cnt = np.bincount(idx[ok], weights=d.ravel()[ok], minlength=a.nbins)
    npx = np.bincount(idx[ok], minlength=a.nbins); area = npx * pas ** 2
    with open(f"{a.outdir}/{lab}.csv", "w") as fh:
        fh.write(f"# {lab}: run {rd}\n# launched {launched:.4g}, detected {d.sum():.6g}, diffractionmode {dm}, "
                 f"scattering PM {' '.join(sc['PM'])} | SM {' '.join(sc['SM'])} | TM {' '.join(sc['TM'])} (sigma m, B m, C)\n"
                 f"# centroid (0-based px) {cx:.3f} {cy:.3f}; pixel {a.pix_um} um = {pas:.4f} arcsec (0.17189 arcsec/um, f=1200 mm); "
                 f"r_max fully on chip {rmax:.2f} arcsec; area = N(pixel centres in annulus) x pixel area\n")
        fh.write("r_in,r_out,counts,area_arcsec2\n")
        for i in range(a.nbins):
            fh.write(f"{edges[i]:.4f},{edges[i+1]:.4f},{cnt[i]:.1f},{area[i]:.4f}\n")
    res[lab] = dict(lam=lam_um, launched=launched, detected=d.sum(), dm=dm, sc=sc, cx=cx, cy=cy, rmax=rmax, edges=edges, cnt=cnt, area=area)

print("RUN HEADERS")
for lab, v in res.items():
    s = v["sc"]; mir = "M1 only" if float(s["SM"][0]) == 0 and float(s["PM"][0]) > 0 else ("none (sigma 0)" if float(s["PM"][0]) == 0 else "M1+M2+M3")
    print(f"{lab}: lambda {v['lam']*1000:.0f} nm, launched {v['launched']:.4g}, detected {v['detected']:.6g}; sigma {s['PM'][0]} m, B {s['PM'][1]} m, C {s['PM'][2]}; "
          f"diffractionmode {v['dm']}; scattering mirrors {mir}; centroid ({v['cx']:.2f}, {v['cy']:.2f}) px; r_max {v['rmax']:.1f}\"")
labs = list(res)
same = all(np.allclose(res[l]["edges"], res[labs[0]]["edges"]) and np.allclose(res[l]["area"], res[labs[0]]["area"]) for l in labs)
print("\nCOMBINED TABLE (annuli identical for all runs: %s)" % same)
print("r_in r_out area_arcsec2 " + " ".join(labs))
e, ar = res[labs[0]]["edges"], res[labs[0]]["area"]
for i in range(a.nbins):
    print(f"{e[i]:.3f} {e[i+1]:.3f} {ar[i]:.2f} " + " ".join(f"{res[l]['cnt'][i]:.0f}" for l in labs))
