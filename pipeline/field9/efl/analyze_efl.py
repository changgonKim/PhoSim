#!/usr/bin/env python3
"""EFL check: image positions of stars at (+-0.1,0), (0,+-0.1) deg (efl/runs.txt) and the 9 fields
(stopD fine runs, option-D setup).  f_local = dX/d(tan theta) by central difference; f_field = X/tan(theta)."""
import glob, json, math, sys
import numpy as np
from astropy.io import fits
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline"); import summarize as S
F9 = "/home/irlab/Desktop/changgon/phosim/pipeline/field9"
def pos(rd, inst):
    d = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float); m = json.load(open(inst + "/field9_meta.json"))
    c = S.analyze(d)["centroid"]; ny, nx = d.shape; p = m["pix"] / 1000
    return -(m["a"] + (c[0] - (nx - 1) / 2) * p), -(m["b"] + (c[1] - (ny - 1) / 2) * p), d.sum(), c
E = {l.split()[0]: l.split()[1:] for l in open(F9 + "/efl/runs.txt") if len(l.split()) == 3}
P = {k: pos(*v) for k, v in E.items()}
for k, v in P.items(): print(f"{k}: image ({v[0]:.6f}, {v[1]:.6f}) mm, centroid px ({v[3][0]:.1f}, {v[3][1]:.1f}), detected {v[2]:.0f}")
t = math.tan(math.radians(0.1))
D = {l.split()[0]: l.split()[1] for l in open(F9 + "/stopD/runs.txt") if len(l.split()) == 2}
c5 = pos(D["D_fine_F5"], F9 + "/inst/D_fine_F5")
fx = (P["efl_xp"][0] - P["efl_xm"][0]) / (2 * t); fy = (P["efl_yp"][1] - P["efl_ym"][1]) / (2 * t)
print(f"local focal length at field centre: f_x = {fx:.3f} mm, f_y = {fy:.3f} mm")
print(f"cross terms (image shift across, per unit tan of field): dY/dtanX {(P['efl_xp'][1]-P['efl_xm'][1])/(2*t):.2e} mm, dX/dtanY {(P['efl_yp'][0]-P['efl_ym'][0])/(2*t):.2e} mm")
for f, (X, Y) in {6: (2.25, 0), 4: (-2.25, 0), 2: (0, .75), 8: (0, -.75), 3: (2.25, .75), 9: (2.25, -.75)}.items():
    p = pos(D[f"D_fine_F{f}"], F9 + f"/inst/D_fine_F{f}")
    s = f"F{f} ({X:+.2f},{Y:+.2f}) deg: image ({p[0]:.5f}, {p[1]:.5f}) mm"
    if X: s += f"; (X-X5)/tan(X) = {(p[0]-c5[0])/math.tan(math.radians(X)):.3f} mm"
    if Y: s += f"; (Y-Y5)/tan(Y) = {(p[1]-c5[1])/math.tan(math.radians(Y)):.3f} mm"
    print(s)
print("1155.4/1200 =", 1155.4 / 1200)
