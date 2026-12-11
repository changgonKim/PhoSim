#!/usr/bin/env python
"""Rescale PhoSim 'ipoly' coefficients for new mirror outer radii, keeping the physical sag unchanged.

PhoSim (raytrace.cpp:445-463, telescopesetup.cpp:509-523, photonmanipulate.cpp:2015-2023):
  sag dz(x,y) = sum_m c_m (x/R)^nx (y/R)^ny,  m = 7*nx + ny  (NPOLY=49, nx,ny = 0..6),
  R = surface outer radius (optics_0.txt column 5);  'ipoly s m c' sets c_m of surface s
  (s = optics row index: 0 pupil, 1 PM, 2 SM, 3 TM).
Invariance:  c'_m = c_m * (R'/R)^(nx+ny).

Usage: rescale_ipoly.py IN_CMD OUT_CMD --old R1 R2 R3 --new R1' R2' R3'
Also verifies (a) analytic sag old vs new at test points, and (b) PhoSim's actual evaluation
(bilinear interpolation on a 1024x1024 polar (r/R, phi) grid) old vs new.
"""
import argparse, math
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("inp"); ap.add_argument("out")
ap.add_argument("--old", type=float, nargs=3, required=True)
ap.add_argument("--new", type=float, nargs=3, required=True)
a = ap.parse_args()
Rold = {1: a.old[0], 2: a.old[1], 3: a.old[2]}
Rnew = {1: a.new[0], 2: a.new[1], 3: a.new[2]}
NN = 7

lines = open(a.inp).read().split("\n")
coef = {1: {}, 2: {}, 3: {}}
out = []
for l in lines:
    t = l.split()
    if len(t) == 4 and t[0] == "ipoly":
        s, m, c = int(t[1]), int(t[2]), float(t[3])
        nx, ny = divmod(m, NN)
        coef[s][m] = c
        cn = c * (Rnew[s] / Rold[s]) ** (nx + ny)
        l = f"ipoly {s} {m} {cn!r}"
    out.append(l)
open(a.out, "w").write("\n".join(out))

def sag(cs, R, x, y):
    return sum(c * (x / R) ** (m // NN) * (y / R) ** (m % NN) for m, c in cs.items())

def sag_grid(cs, R, x, y, P=1024):
    """Emulate PhoSim: tabulate on polar grid r_j=j/(P-1), phi_l=2*pi*l/P, bilinear interpolate."""
    r = math.hypot(x, y) / R; ph = math.atan2(y, x) % (2 * math.pi)
    j = min(int(r * (P - 1)), P - 2); fr = r * (P - 1) - j
    l = int(ph / (2 * math.pi) * P) % P; fp = ph / (2 * math.pi) * P - int(ph / (2 * math.pi) * P)
    def node(jj, ll):
        rr = jj / (P - 1); pp = 2 * math.pi * (ll % P) / P
        return sag(cs, 1.0, rr * math.cos(pp), rr * math.sin(pp))
    return ((1 - fr) * (1 - fp) * node(j, l) + fr * (1 - fp) * node(j + 1, l)
            + (1 - fr) * fp * node(j, l + 1) + fr * fp * node(j + 1, l + 1))

rng = np.random.default_rng(1)
names = {1: "PM", 2: "SM", 3: "TM"}
print("terms used (m -> x^nx y^ny):", sorted({m for s in coef for m in coef[s]}))
for s in (1, 2, 3):
    newc = {m: c * (Rnew[s] / Rold[s]) ** (sum(divmod(m, NN))) for m, c in coef[s].items()}
    rlim = min(Rold[s], Rnew[s]) * 0.98
    pts = [(0, 0), (0.5 * rlim, 0), (0, 0.5 * rlim), (-0.3 * rlim, 0.7 * rlim), (0.7 * rlim, -0.6 * rlim)]
    pts += [tuple(p) for p in rng.uniform(-rlim / 1.5, rlim / 1.5, (5, 2))]
    da = max(abs(sag(coef[s], Rold[s], x, y) - sag(newc, Rnew[s], x, y)) for x, y in pts)
    dg = [abs(sag_grid(coef[s], Rold[s], x, y) - sag_grid(newc, Rnew[s], x, y)) for x, y in pts]
    ga = [abs(sag_grid(coef[s], Rold[s], x, y) - sag(coef[s], Rold[s], x, y)) for x, y in pts]
    zmax = max(abs(sag(coef[s], Rold[s], x, y)) for x, y in pts)
    print(f"{names[s]}: R {Rold[s]:.4f} -> {Rnew[s]:.4f}; {len(pts)} test pts within r<={rlim:.1f} mm; "
          f"|sag|max {zmax:.4f} mm; analytic |old-new| max {da:.2e} mm; "
          f"PhoSim-grid |old-new| max {max(dg):.2e} mm; grid-vs-analytic error (old) max {max(ga):.2e} mm")
