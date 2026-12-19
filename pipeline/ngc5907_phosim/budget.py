#!/usr/bin/env python3
"""Photon budget from a test image (1 nm case). Noise target: 0.3 mag at 31 mag/arcsec^2 in 34" bins (10x10 px)
at |z| = 2-10 arcmin (|R| <= 450"). Signal photons per bin scale with launched photons N:
  N_sig = N * (det/launched) * F_bin(31) / F_total.   Other light per bin B (measured, stars masked) also scales with N.
  sigma_mag = 1.0857 sqrt(N_sig + B) / N_sig = 0.3  ->  N.
Star mask: pixels within r_px = 2 + 3*max(0, 16-g) of each catalog star (g<21).
Usage: budget.py IMAGE WCS_JSON LAUNCHED"""
import csv, json, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
H = sys.path[0]; d = fits.getdata(sys.argv[1]).astype(float); cw = json.load(open(sys.argv[2])); L = float(sys.argv[3])
info = json.load(open(f"{H}/scene/scene_info.json"))
w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = cw["crval"]; w.wcs.crpix = cw["crpix"]; w.wcs.cd = np.array(cw["cd"])
ny, nx = d.shape; yy, xx = np.indices(d.shape); ra, dec = w.pixel_to_world_values(xx, yy)
RA0, DEC0 = info["center"]; p = np.radians(info["disk"]["pa"])
xi = (ra - RA0) * np.cos(np.radians(DEC0)) * 3600; eta = (dec - DEC0) * 3600
R = xi * np.sin(p) + eta * np.cos(p); z = xi * np.cos(p) - eta * np.sin(p)
mask = np.zeros(d.shape, bool)
st = [r for r in csv.DictReader(l for l in open(f"{H}/scene/stars_gaia_dr3.csv") if not l.startswith("#"))]
sx, sy = w.world_to_pixel_values(np.array([float(r["ra"]) for r in st]), np.array([float(r["dec"]) for r in st]))
for x0, y0, g in zip(sx, sy, [float(r["g"]) for r in st]):
    r = 2 + 3 * max(0, 16 - g); i0, i1 = int(max(0, y0 - r - 1)), int(min(ny, y0 + r + 2)); j0, j1 = int(max(0, x0 - r - 1)), int(min(nx, x0 + r + 2))
    if i1 <= i0 or j1 <= j0: continue
    sub = (yy[i0:i1, j0:j1] - y0) ** 2 + (xx[i0:i1, j0:j1] - x0) ** 2 <= r * r; mask[i0:i1, j0:j1] |= sub
reg = (np.abs(z) >= 120) & (np.abs(z) <= 600) & (np.abs(R) <= 450)
use = reg & ~mask
B_per_pix = d[use].mean(); npix_bin = 100
B = B_per_pix * npix_bin                                       # other light per 10x10 bin at this N
det = d.sum() / L
F31 = 10 ** (-0.4 * 31) * npix_bin * (20 * 0.17189) ** 2
mtot = -2.5 * np.log10(10 ** (-0.4 * info["disk"]["g_total"]) + 10 ** (-0.4 * info["stream"]["g_total"]) + 10 ** (-0.4 * info["stars"]["g_total"]))
Ftot = 10 ** (-0.4 * mtot)
sig_per_N = det * F31 / Ftot; B_per_N = B / L
# solve 1.0857^2 (s N + b N) = 0.09 s^2 N^2  ->  N = 1.0857^2 (s + b) / (0.09 s^2)
Nreq = 1.0857 ** 2 * (sig_per_N + B_per_N) / (0.09 * sig_per_N ** 2)
Nreq0 = 1.0857 ** 2 / (0.09 * sig_per_N)
mu_other = -2.5 * np.log10(B_per_pix / L * Ftot / det / (20 * 0.17189) ** 2)
out = dict(launched_test=L, det_over_launched=det, region_pixels=int(reg.sum()), unmasked_pixels=int(use.sum()),
           other_light_mean_counts_per_pix=B_per_pix, other_light_mag_arcsec2=float(mu_other),
           signal_counts_per_bin_per_launched=sig_per_N, other_counts_per_bin_per_launched=B_per_N,
           N_required_with_other_light=float(Nreq), N_required_signal_only=float(Nreq0),
           signal_counts_per_bin_at_Nreq=float(sig_per_N * Nreq), other_counts_per_bin_at_Nreq=float(B_per_N * Nreq))
print(json.dumps(out, indent=1))
