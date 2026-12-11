#!/usr/bin/env python
"""Find the N brightest spots on a PhoSim e-image and match them to Zemax angle fields.

Usage: measure_spots.py E_IMAGE.fits.gz --pix UM [--n 9] [--efl MM] [--win PX] [--json OUT]

Spot finding: repeatedly take the brightest pixel, centroid in a (2*win+1)^2 box,
blank the box. Positions are reported in microns relative to the chip centre
((nx-1)/2, (ny-1)/2 in 0-based pixels).
Field matching: tries all 8 flip/swap mappings of the paraxial f*tan(X), f*tan(Y)
prediction and keeps the one with the smallest RMS residual.
"""
import argparse, json, math, itertools
import numpy as np
from astropy.io import fits

FIELDS = {1: (-2.25, .75), 2: (0, .75), 3: (2.25, .75), 4: (-2.25, 0), 5: (0, 0),
          6: (2.25, 0), 7: (-2.25, -.75), 8: (0, -.75), 9: (2.25, -.75)}

ap = argparse.ArgumentParser()
ap.add_argument("image"); ap.add_argument("--pix", type=float, required=True)
ap.add_argument("--n", type=int, default=9); ap.add_argument("--efl", type=float, default=1155.414)
ap.add_argument("--win", type=int, default=50); ap.add_argument("--json")
a = ap.parse_args()

d = fits.getdata(a.image).astype(float); ny, nx = d.shape
cx0, cy0 = (nx - 1) / 2, (ny - 1) / 2
w = d.copy(); spots = []
for _ in range(a.n):
    py, px = np.unravel_index(w.argmax(), w.shape)
    y0, y1, x0, x1 = max(py - a.win, 0), min(py + a.win + 1, ny), max(px - a.win, 0), min(px + a.win + 1, nx)
    c = w[y0:y1, x0:x1]; yy, xx = np.mgrid[y0:y1, x0:x1]; f = c.sum()
    if f <= 0: break
    spots.append(dict(xu=((xx * c).sum() / f - cx0) * a.pix, yu=((yy * c).sum() / f - cy0) * a.pix,
                      flux=float(f), peak=float(c.max())))
    w[y0:y1, x0:x1] = 0
print(f"image {nx}x{ny}, pix {a.pix} um, total {d.sum():.4g}; {len(spots)} spots, "
      f"{sum(s['flux'] for s in spots):.4g} counts inside the {2*a.win+1}px boxes")

par = {i: (1000 * a.efl * math.tan(math.radians(X)), 1000 * a.efl * math.tan(math.radians(Y))) for i, (X, Y) in FIELDS.items()}
best = None
for sx, sy, swap in itertools.product((1, -1), (1, -1), (0, 1)):
    pred = {i: ((sx * p[1], sy * p[0]) if swap else (sx * p[0], sy * p[1])) for i, p in par.items()}
    assign, cost = {}, 0.0
    for s in spots:
        i = min(pred, key=lambda k: (s["xu"] - pred[k][0]) ** 2 + (s["yu"] - pred[k][1]) ** 2)
        assign[i] = s; cost += (s["xu"] - pred[i][0]) ** 2 + (s["yu"] - pred[i][1]) ** 2
    if len(assign) == len(spots) and (best is None or cost < best[0]):
        best = (cost, (sx, sy, swap), assign, pred)
cost, (sx, sy, swap), assign, pred = best
print(f"best mapping: chip x = {sx:+d}*f*tan({'Y' if swap else 'X'}), chip y = {sy:+d}*f*tan({'X' if swap else 'Y'})"
      f"   (rms residual {math.sqrt(cost/len(assign)):.1f} um)")
print("id | Zemax X,Y deg | measured x,y um | paraxial x,y um | meas-parax x,y um | flux | peak")
out = {}
for i in sorted(FIELDS):
    X, Y = FIELDS[i]
    if i not in assign:
        print(f"{i} | {X:+.2f},{Y:+.2f} | MISSING"); continue
    s = assign[i]; p = pred[i]
    print(f"{i} | {X:+.2f},{Y:+.2f} | {s['xu']:+.1f},{s['yu']:+.1f} | {p[0]:+.1f},{p[1]:+.1f} | "
          f"{s['xu']-p[0]:+.1f},{s['yu']-p[1]:+.1f} | {s['flux']:.4g} | {s['peak']:.4g}")
    out[i] = dict(X=X, Y=Y, x_um=s["xu"], y_um=s["yu"], flux=s["flux"], peak=s["peak"])
if a.json:
    json.dump(dict(mapping=dict(sx=sx, sy=sy, swap=swap), spots=out), open(a.json, "w"), indent=1)
