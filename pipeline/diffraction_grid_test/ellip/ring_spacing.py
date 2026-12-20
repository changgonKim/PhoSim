#!/usr/bin/env python3
"""Ring maxima along X and Y through the core centroid (psfmetrics centroid, not the brightest pixel).
Cut: X cut = image values interpolated linearly to y = cy for every column (positions = column centre - cx); Y cut likewise
at x = cx. Each half-cut (+ and - side) is flattened: log10(value) minus a smooth trend (quadratic fit of log10 value vs
log10 r over 1.5-20 um). Ring maxima = scipy find_peaks on the flattened cut with distance >= 6 px (1.16 um) and prominence
>= 0.03 dex, beyond 1.5 um, refined with a 3-point parabola; first 10 per side.
Reported: positions per side, ring radius = mean of the two sides (ring by ring), successive spacings, and the mean spacing
= slope of a straight-line fit of position vs ring number (rings 1-10), per side and for the mean.
Usage: ring_spacing.py IMAGE [IMAGE ...]  (writes ring_spacing.txt / .json)"""
import json, sys
import numpy as np
from astropy.io import fits
from scipy.signal import find_peaks
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline"); from psfmetrics import metrics
PX = 0.193671875; NR = 10; out = {}; L = []
def rings(pos, val):
    o = np.argsort(pos); pos, val = pos[o], np.maximum(val[o], 0.5)
    lv = np.log10(val); s = (pos > 1.5) & (pos < 20)
    tr = np.polyval(np.polyfit(np.log10(pos[s]), lv[s], 2), np.log10(np.maximum(pos, 1e-3))); fl = lv - tr
    pk, _ = find_peaks(fl, distance=6, prominence=0.03); pk = pk[pos[pk] > 1.5][:NR]; res = []
    for k in pk:
        a, b, c = fl[k - 1], fl[k], fl[k + 1]; den = a - 2 * b + c; dx = 0.5 * (a - c) / den if den else 0.0
        res.append(pos[k] + dx * PX)
    return np.array(res)
def slope(v): return float(np.polyfit(np.arange(1, len(v) + 1), v, 1)[0]) if len(v) > 2 else float("nan")
for f in sys.argv[1:]:
    d = fits.getdata(f).astype(float); m = metrics(d); cx, cy = m["cx"], m["cy"]; n = d.shape[0]
    y0 = int(np.floor(cy)); wy = cy - y0; xcut = (1 - wy) * d[y0] + wy * d[y0 + 1]
    x0 = int(np.floor(cx)); wx = cx - x0; ycut = (1 - wx) * d[:, x0] + wx * d[:, x0 + 1]
    p = (np.arange(n) - cx) * PX; q = (np.arange(n) - cy) * PX; r = {}
    for lab, pos, cut in (("X", p, xcut), ("Y", q, ycut)):
        plus = rings(pos[pos > 0], cut[pos > 0]); minus = rings(-pos[pos < 0], cut[pos < 0])
        k = min(len(plus), len(minus)); rad = 0.5 * (plus[:k] + minus[:k])
        r[lab] = dict(plus=plus.tolist(), minus=minus.tolist(), radius=rad.tolist(), spacing=np.diff(rad).tolist(),
                      mean_spacing=slope(rad), mean_spacing_plus=slope(plus), mean_spacing_minus=slope(minus))
    out[f] = dict(cx=cx, cy=cy, **r)
    L.append(f"{f.split('/')[-1]}: centroid ({cx:.3f}, {cy:.3f}) px")
    for lab in ("X", "Y"):
        R = r[lab]
        L.append(f"  {lab} + side [um]: " + " ".join(f"{v:.2f}" for v in R["plus"]) + f"   (spacing fit {R['mean_spacing_plus']:.3f})")
        L.append(f"  {lab} - side [um]: " + " ".join(f"{v:.2f}" for v in R["minus"]) + f"   (spacing fit {R['mean_spacing_minus']:.3f})")
        L.append(f"  {lab} mean radius:   " + " ".join(f"{v:.2f}" for v in R["radius"]))
        L.append(f"  {lab} spacings:      " + " ".join(f"{v:.2f}" for v in R["spacing"]) + f"   mean spacing (fit) {R['mean_spacing']:.3f} um")
    L.append(f"  mean spacing Y/X = {r['Y']['mean_spacing']/r['X']['mean_spacing']:.4f}")
open("ring_spacing.txt", "w").write("\n".join(L) + "\n"); json.dump(out, open("ring_spacing.json", "w"), indent=1)
print("\n".join(L))
