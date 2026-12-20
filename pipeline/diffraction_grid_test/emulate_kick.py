#!/usr/bin/env python3
"""Offline emulation of PhoSim v6.3.1's pupilscreen diffraction kick (photonmanipulate.cpp:1490-1546 and 101-128):
focalscreen = |FFT_512(mask)|^2 (fftshifted), kick of screen pixel (i,j) = sqrt(i^2+j^2) * lambda/D / (512/D_px).
For each screen (1x, 2x, 4x) compare with the ideal Airy pattern of a 400 mm circular pupil:
 - X cut (j = 0 row, as the X profile through the PSF centre), and the azimuthal mean, in focal-plane um at f/3.0, 600 nm
   (lambda/D = 1.8 um); ratio to Airy in 1 um bins at 2-16 um; maximum kick along x and on the diagonal;
 - energy fraction beyond 8 lambda/D (true Airy: 1 - EE(8 lambda/D)).
Writes emulate_kick.txt and emulate_kick.json."""
import json
import numpy as np
from scipy.special import j0, j1
LD = 1.8  # um per lambda/D at f/3, 600 nm
def airy(v):  # v = pi * r / (lambda/D)
    v = np.where(v == 0, 1e-12, v); return (2 * j1(v) / v) ** 2
def airy_cut(rld): return airy(np.pi * rld)
out = {}; lines = []
for f in (1, 2, 4):
    M = np.load(f"screens/pupilscreen_x{f}_mask.npy").astype(float); Dpx = 16 * f; N = 512
    I = np.abs(np.fft.fftshift(np.fft.fft2(M))) ** 2; I /= I.sum()
    step = Dpx / N  # lambda/D per screen pixel
    c = N // 2; ii, jj = np.indices(I.shape); r = np.hypot(ii - c, jj - c) * step   # lambda/D
    # Airy normalised the same way: per screen pixel, total over infinite plane = 1 -> I_airy(0) = (pi/4) step^2
    a0 = np.pi / 4 * step ** 2
    xcut = I[c, c:] ; xr = np.arange(len(xcut)) * step
    ratio_x = xcut / (a0 * airy_cut(xr))
    rows = []
    for lo in range(2, 16):
        m = (xr * LD >= lo) & (xr * LD < lo + 1)
        mr = (r * LD >= lo) & (r * LD < lo + 1)
        ax = (xcut[m]).sum() / (a0 * airy_cut(xr[m])).sum() if m.any() else np.nan
        az = I[mr].sum() / (a0 * airy_cut(r[mr])).sum() if mr.any() else np.nan
        rows.append((lo, lo + 1, ax, az))
    beyond8 = I[r > 8].sum(); maxx = (N / 2) * step; maxd = maxx * np.sqrt(2)
    # true Airy EE(8 lambda/D)
    v = np.pi * 8; ee8 = 1 - j0(v) ** 2 - j1(v) ** 2
    out[f] = dict(D_px=Dpx, step_ld=step, step_um=step * LD, max_x_ld=maxx, max_x_um=maxx * LD, max_diag_ld=maxd,
                  max_diag_um=maxd * LD, frac_beyond_8ld=float(beyond8), airy_frac_beyond_8ld=float(1 - ee8),
                  ratio_bins=[dict(r_um=[a, b], xcut_over_airy=float(x), azimean_over_airy=float(z)) for a, b, x, z in rows])
    lines.append(f"screen {f}x: pupil {Dpx} px across, kick step {step:.4f} lambda/D = {step*LD:.4f} um, "
                 f"max kick along x {maxx:.1f} lambda/D = {maxx*LD:.1f} um, diagonal {maxd:.1f} lambda/D = {maxd*LD:.1f} um; "
                 f"energy beyond 8 lambda/D {beyond8:.4f} (Airy {1-ee8:.4f})")
    lines.append("   r [um]   X-cut/Airy   azimuthal/Airy")
    for a, b, x, z in rows: lines.append(f"   {a:2d}-{b:2d}    {x:8.3f}     {z:8.3f}")
open("emulate_kick.txt", "w").write("\n".join(lines) + "\n"); json.dump(out, open("emulate_kick.json", "w"), indent=1)
print("\n".join(lines))
