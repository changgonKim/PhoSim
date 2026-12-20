#!/usr/bin/env python3
"""Elliptical pupilscreen.fits for PhoSim v6.3.1, 4x sampling (same convention as ../make_pupilscreen_fine.py FACTOR 4):
512^2 screen, pixel = 400 mm / 64 = 6.25 mm, PADDING 32, PSCALE 102.4 (= PADDING*64/20), the same correction for the
row stride of Screen::downsample (screen.cpp:45-56; header cards read by position 9/10/11).
Pupil: ellipse with full axes WX (along X) and WY (along Y) in mm, centred on the screen (255.5, 255.5), hard edge
(pixel lit if its centre is inside).
Axis convention: PhoSim fills inscreen[i][j] = pupil_values[j*512 + i] (photonmanipulate.cpp:1496) and the kick x comes
from the first FFT index i (photonmanipulate.cpp:122-127), so kick x is conjugate to the mask's column index (second
numpy index, j). The mask is therefore built as M[row = y, column = x].
Usage: make_pupilscreen_ellip.py OUT.fits WX_mm WY_mm"""
import sys
import numpy as np
from astropy.io import fits
N = 512; pad = 32.0; pix = 6.25; WX, WY = float(sys.argv[2]), float(sys.argv[3])
ii, jj = np.indices((N, N))           # ii = row (y), jj = column (x)
ax, by = WX / 2 / pix, WY / 2 / pix
M = ((((jj - 255.5) / ax) ** 2 + ((ii - 255.5) / by) ** 2) < 1).astype(float)
newf = M.ravel(); P = np.zeros(N * N + 256)
for q in range(N * N):
    P[q + 256] = 4 * newf[q] - P[q]
F = np.zeros(1024 * 1024); F[0:2 * len(P):2] = P / 2; F[1:2 * len(P):2] = P / 2
Fd = F.astype(np.float32); new = np.zeros((N, N))
for k in range(2):
    for l in range(2):
        new += 0.25 * Fd[(2 * ii + k) * N + (2 * jj + l)]
cols = np.where(M.any(0))[0]; rows = np.where(M.any(1))[0]
print(f"ellipse {WX} x {WY} mm = {2*ax:.2f} x {2*by:.2f} px; lit {int(M.sum())} px (ideal {np.pi*ax*by:.1f}); "
      f"lit width X {len(cols)} px = {len(cols)*pix:.1f} mm, Y {len(rows)} px = {len(rows)*pix:.1f} mm; "
      f"max|emulated - mask| {np.abs(new - M).max():.1e}")
h = fits.Header(); h["FILLER1"] = 0; h["FILLER2"] = 0; h["FILLER3"] = 0
h["DATAMAX"] = (1.0, "card 9: amplitude normalisation"); h["PADDING"] = (pad, "card 10")
h["PSCALE"] = (pad * 64 / 20.0, "card 11: pixel = 400mm/64 = 6.25 mm")
h["PUPILWX"] = (WX, "ellipse full width X [mm]"); h["PUPILWY"] = (WY, "ellipse full width Y [mm]")
fits.PrimaryHDU(F.reshape(1024, 1024).astype(np.float32), header=h).writeto(sys.argv[1], overwrite=True)
np.save(sys.argv[1].replace(".fits", "_mask.npy"), M.astype(np.uint8))
c = fits.getheader(sys.argv[1]).cards; print("cards", [(n, c[n-1].keyword, c[n-1].value) for n in (9, 10, 11)])
