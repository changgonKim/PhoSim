#!/usr/bin/env python3
"""Option-D checks for field9 (copy of check/analyze_checks.py): core/centroid (fine chip), detected/launched (42 mm chip)."""
import glob, json, re, sys
import numpy as np
from astropy.io import fits
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline")
import summarize as S

F9 = "/home/irlab/Desktop/changgon/phosim/pipeline/field9"
runs = dict(l.split() for l in open(f"{F9}/stopD/runs.txt") if len(l.split()) == 2)
# Zemax image positions (mm, Zemax frame): 2023 NSC file python_code/src/paris/MESSIER.zmx detectors
ZPARIS = {1: (-47.15241238692, 15.75805115955), 2: (0.0, 15.71341170285), 3: (47.15241238692, 15.75805115955),
          4: (-47.15365958169, 0.04325629638), 5: (0.0, -0.00018305124), 6: (47.15365958169, 0.04325629638),
          7: (-47.15588893451, -15.66329447667), 8: (0.0, -15.70451942941), 9: (47.15588893451, -15.66329447667)}
ZUSER = {3: (47.15238, 15.75809), 9: (47.15601, -15.66325)}


def load(n):
    rd = runs[n]
    d = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float)
    log = open(rd + "/run.log").read()
    launched = float(re.search(r"^Photons:\s*([0-9.eE+]+)", log, re.M).group(1))
    meta = json.load(open(f"{F9}/inst/{n}/field9_meta.json"))
    el = open(rd + "/exit_status").read().split()
    return d, launched, meta, el


out = {}
print("FINE CHIP (0.193671875 um, 1024 px), sigma 0, 1e7 photons")
for n in ["ps200_old_fine_F5", "Dnops_fine_F5"] + [f"D_fine_F{f}" for f in range(1, 10)]:
    if n not in runs: continue
    d, L, m, el = load(n); r = S.analyze(d); ny, nx = d.shape
    dx = r["centroid"][0] - (nx - 1) / 2; dy = r["centroid"][1] - (ny - 1) / 2
    p = m["pix"] / 1000.0
    X = -(m["a"] + dx * p); Y = -(m["b"] + dy * p)
    f = m["field"]; zx, zy = ZPARIS[f]
    s = (f"{n}: exit {el[0]} {el[1]}s; centroid Zemax-frame ({X:.5f}, {Y:.5f}) mm; vs Zemax2023 "
         f"({(X-zx)*1e3:+.2f}, {(Y-zy)*1e3:+.2f}) um")
    if f in ZUSER:
        ux, uy = ZUSER[f]; s += f"; vs given ({(X-ux)*1e3:+.2f}, {(Y-uy)*1e3:+.2f}) um"
    s += (f"; FWHM {r['fwhm_profile']*m['pix']:.3f} um, EE50 {r['ee50']*m['pix']:.3f} um, EE80 {r['ee80']*m['pix']:.3f} um, "
          f"peak {r['max']:.0f}, det/launched {d.sum()/L:.4f}")
    print(s)
    out[n] = dict(X=X, Y=Y, fwhm_um=r["fwhm_profile"] * m["pix"], ee50_um=r["ee50"] * m["pix"],
                  ee80_um=r["ee80"] * m["pix"], peak=r["max"], det=d.sum(), launched=L, elapsed=float(el[1]))

print("\n42 mm CHIP (20 um, 2100 px), sigma 0, 1e7 photons: detected / launched")
for f in range(1, 10):
    row = f"F{f}"
    for tag in ("D",):
        n = f"{tag}_big_F{f}"
        if n not in runs: continue
        d, L, m, el = load(n)
        out[n] = dict(det=d.sum(), launched=L, elapsed=float(el[1]))
        row += f"  {tag}R: {d.sum()/L:.4f} ({el[1]}s)"
    print(row)
json.dump(out, open(f"{F9}/stopD/checks_D.json", "w"), indent=1)
