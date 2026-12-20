#!/usr/bin/env python3
"""Entrance-pupil footprint of option D (on-axis F5, 600 nm, SM stop) from a PhoSim v6.3.1 event file.
Rows: surface 0 = photon start, 200 = pupil1 plane (z = 0, entrance), 204 = detector surface. Only photons with a 204 row
(they passed the SM stop and the other mirrors) are used. In the pupil1 plane (global x, y):
 - full widths in X and Y (min/max), the centre, convex-hull area;
 - moment ellipse: for a uniformly filled ellipse cov = diag(a^2, b^2)/4 -> full axes 2a, 2b, and the axis angle;
 - boundary: in 360 azimuth bins about the centre, the outermost radius; compared with the moment ellipse and with a
   least-squares ellipse fitted to these boundary points (residual rms and max, mm).
Writes pupil_footprint.txt / .json and pupil_footprint_mask_6p25mm.npy (the measured footprint rasterised on a 6.25 mm grid)."""
import json, sys
import numpy as np
from astropy.io import fits
from scipy.spatial import ConvexHull
f = fits.open(sys.argv[1], memmap=True); t = f[1].data
s = np.asarray(t["surface"]); x = np.asarray(t["x"], float); y = np.asarray(t["y"], float)
start = np.cumsum(s == 0) - 1; det = np.zeros(start.max() + 1, bool); det[start[s == 204]] = True
m = (s == 200) & det[start]; X, Y = x[m], y[m]
L = [f"photons started {start.max()+1}, reaching the detector {det.sum()}, pupil1-plane points used {m.sum()}"]
cx, cy = X.mean(), Y.mean(); u, v = X - cx, Y - cy
C = np.cov(np.c_[u, v].T); w, V = np.linalg.eigh(C); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
A2, B2 = 4 * np.sqrt(w[::-1])           # full axes (major, minor)
hull = ConvexHull(np.c_[u, v]); area = hull.volume
L.append(f"full width X {X.max()-X.min():.2f} mm (x {X.min():.2f} .. {X.max():.2f}); full width Y {Y.max()-Y.min():.2f} mm (y {Y.min():.2f} .. {Y.max():.2f})")
L.append(f"centroid ({cx:.2f}, {cy:.2f}) mm; covariance xx {C[0,0]:.1f} yy {C[1,1]:.1f} xy {C[0,1]:.2f} mm^2")
L.append(f"moment ellipse: full axes {A2:.2f} x {B2:.2f} mm, major axis at {ang:.2f} deg from +X; area {np.pi*A2*B2/4:.0f} mm^2")
L.append(f"convex-hull area {area:.0f} mm^2 (equal-area circle {2*np.sqrt(area/np.pi):.2f} mm)")
# boundary
th = np.arctan2(v, u); r = np.hypot(u, v); nb = 360; k = ((th + np.pi) / (2 * np.pi) * nb).astype(int) % nb
rb = np.zeros(nb); tb = np.zeros(nb)
for i in range(nb):
    sel = k == i; j = np.argmax(r[sel]); rb[i] = r[sel][j]; tb[i] = th[sel][j]
bx, by = rb * np.cos(tb), rb * np.sin(tb)
# least-squares ellipse (axis-aligned + rotation): general conic fit A x^2 + B xy + C y^2 + D x + E y = 1
M = np.c_[bx**2, bx*by, by**2, bx, by]; p = np.linalg.lstsq(M, np.ones(nb), rcond=None)[0]
Aq, Bq, Cq, Dq, Eq = p
x0, y0 = np.linalg.solve([[2*Aq, Bq], [Bq, 2*Cq]], [-Dq, -Eq]); F = 1 + Aq*x0**2 + Bq*x0*y0 + Cq*y0**2
ev, evec = np.linalg.eigh([[Aq, Bq/2], [Bq/2, Cq]]); semi = np.sqrt(F / ev)
order = np.argsort(semi)[::-1]; semi = semi[order]; evec = evec[:, order]; fang = np.degrees(np.arctan2(evec[1, 0], evec[0, 0]))
def ell_r(t, a, b, phi, x0=0, y0=0):
    # radius from (0,0) of the ellipse along direction t (approx for small centre offset)
    c, s_ = np.cos(t - np.radians(phi)), np.sin(t - np.radians(phi)); return a * b / np.sqrt((b * c) ** 2 + (a * s_) ** 2)
res_m = rb - ell_r(tb, A2 / 2, B2 / 2, ang)
# boundary residual about fitted ellipse: shift points to its centre
tb2 = np.arctan2(by - y0, bx - x0); rb2 = np.hypot(bx - x0, by - y0); res_f = rb2 - ell_r(tb2, semi[0], semi[1], fang)
L.append(f"boundary-fit ellipse: full axes {2*semi[0]:.2f} x {2*semi[1]:.2f} mm, major axis at {fang:.2f} deg, centre offset ({x0:.2f}, {y0:.2f}) mm")
L.append(f"boundary residual about the boundary-fit ellipse: rms {res_f.std():.2f} mm, max |res| {np.abs(res_f).max():.2f} mm; "
         f"about the moment ellipse: rms {res_m.std():.2f} mm, mean {res_m.mean():+.2f} mm")
# Y extent asymmetry (top vs bottom half widths) - egg shape?
L.append(f"half widths about the centroid: +X {X.max()-cx:.2f}, -X {cx-X.min():.2f}, +Y {Y.max()-cy:.2f}, -Y {cy-Y.min():.2f} mm")
for yy0 in (-150, -100, 0, 100, 150):
    sel = np.abs(v - yy0) < 2; L.append(f"  X width at y-cy = {yy0:+4d} mm: {u[sel].max()-u[sel].min():.2f} mm")
# rasterised footprint mask on 6.25 mm pixels (centred on the centroid), for the screen
pix = 6.25; n = 80; g = (np.arange(n) - n / 2 + 0.5) * pix
H, _, _ = np.histogram2d(v, u, bins=[np.r_[g - pix / 2, g[-1] + pix / 2]] * 2)
np.save("pupil_footprint_hist_6p25mm.npy", H)
open("pupil_footprint.txt", "w").write("\n".join(L) + "\n")
json.dump(dict(n=int(m.sum()), width_x=float(X.max()-X.min()), width_y=float(Y.max()-Y.min()), centroid=[cx, cy], moment_axes=[A2, B2],
               moment_angle=ang, fit_axes=[2*semi[0], 2*semi[1]], fit_angle=fang, fit_centre=[x0, y0], hull_area=area,
               resid_fit_rms=float(res_f.std()), resid_fit_max=float(np.abs(res_f).max()),
               boundary=dict(theta=tb.tolist(), r=rb.tolist())), open("pupil_footprint.json", "w"))
print("\n".join(L))
