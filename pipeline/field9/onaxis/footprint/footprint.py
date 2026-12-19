#!/usr/bin/env python3
"""On-axis (F5) beam footprints on PM, SM, TM from a PhoSim v6.3.1 event file (option-D setup, smooth, 480 nm).
Event rows: surface 0/1/99 = photon start, 200 = pupil1 plane, 201 PM, 202 SM, 203 TM, 204 detector surface,
304 pixel. Mirror hits are in global coordinates (logged after transformInverse). Only photons that reach the
detector (have a 204 row) are used. For each mirror the hit points are fitted with a plane (PCA); the footprint
is measured in that plane: full extent along the two principal axes, and the diameter of the circle with the
same convex-hull area. The pupil1-plane (entrance) footprint is given for comparison.
Usage: footprint.py EVENTFILE"""
import sys
import numpy as np
from astropy.io import fits
from scipy.spatial import ConvexHull
t = fits.getdata(sys.argv[1], 1)
x, y, z, s = (np.asarray(t[c], float) for c in ("x", "y", "z")), None, None, None
x, y, z = (np.asarray(t[c], float) for c in ("x", "y", "z")); s = np.asarray(t["surface"])
start = np.cumsum(s == 0) - 1                     # photon index of each row
det = np.zeros(start.max() + 1, bool); det[start[s == 204]] = True
print(f"photons started {start.max()+1}, reaching detector {det.sum()}")
names = {200: "entrance (pupil1 plane)", 201: "PM", 202: "SM", 203: "TM"}
for code, nm in names.items():
    m = (s == code) & det[start]
    P = np.c_[x[m], y[m], z[m]]; c = P.mean(0); U, S, Vt = np.linalg.svd(P - c, full_matrices=False)
    q = (P - c) @ Vt[:2].T                         # in-plane coordinates
    ext = q.max(0) - q.min(0); hull = ConvexHull(q); deq = 2 * np.sqrt(hull.volume / np.pi)
    rms_off = np.sqrt(np.mean(((P - c) @ Vt[2]) ** 2))
    cen = c
    print(f"{nm:24s} n={m.sum():6d}  extent along principal axes {ext[0]:.2f} x {ext[1]:.2f} mm; "
          f"equal-area circle diameter {deq:.2f} mm; centre (global) ({cen[0]:.2f}, {cen[1]:.2f}, {cen[2]:.2f}) mm; "
          f"rms out-of-plane {rms_off:.3f} mm; normal {Vt[2].round(4)}")
