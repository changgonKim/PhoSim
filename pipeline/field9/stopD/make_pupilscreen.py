#!/usr/bin/env python3
"""pupilscreen.fits that makes PhoSim v6.3.1's second-kick diffraction identical to the native one
for a 400 mm (R=200 mm) circular pupil, independent of pupil1's outer radius.
Native (atmosphere off): 512^2 screen, pupil = pixels with (i-255.5)^2+(j-255.5)^2 < 8^2, padding 32,
kick per screen pixel = lambda/(64 R).  Pupilscreen path: kick per pixel = scale*1e-3*lambda/(512*20*pad)
-> scale = 160*pad/R = 25.6 for pad 32, R 200 mm.
The 1024^2 file is read through Screen::downsample, which uses a row stride of 512 instead of 1024:
new[i][j] = 0.25*(P[q] + P[q+256]), q = 512 i + j, P[p] = F[2p] + F[2p+1] (F = flat file).  We solve this
chain for P so that the downsampled screen equals the native mask exactly (values may be negative).
Header keywords are read by position: card 9 = datamax, 10 = padding, 11 = scale."""
import sys
import numpy as np
from astropy.io import fits
N = 512; R = 200.0; pad = 32
ii, jj = np.indices((N, N))
M = (((ii - 255.5) ** 2 + (jj - 255.5) ** 2) * 20.0 ** 2 < (20.0 * N / (2 * pad)) ** 2).astype(float)
newf = M.ravel()
P = np.zeros(N * N + 256)
for q in range(N * N):
    P[q + 256] = 4 * newf[q] - P[q]
F = np.zeros(1024 * 1024)
F[0:2 * len(P):2] = P / 2; F[1:2 * len(P):2] = P / 2
# emulate PhoSim downsample
Fd = F.astype(np.float32)
new = np.zeros((N, N))
for k in range(2):
    for l in range(2):
        idx = (2 * ii + k) * N + (2 * jj + l)
        new += 0.25 * Fd[idx]
print("pupil pixels", int(M.sum()), "max |emulated - native|", np.abs(new - M).max(), "max|F|", np.abs(F).max())
h = fits.Header()
h["FILLER1"] = 0; h["FILLER2"] = 0; h["FILLER3"] = 0
h["DATAMAX"] = (1.0, "card 9: amplitude normalisation"); h["PADDING"] = (float(pad), "card 10")
h["PSCALE"] = (160.0 * pad / R, "card 11")
hdu = fits.PrimaryHDU(F.reshape(1024, 1024).astype(np.float32), header=h)
hdu.writeto(sys.argv[1], overwrite=True)
c = fits.getheader(sys.argv[1]).cards
for n in (9, 10, 11): print(n, c[n - 1].keyword, c[n - 1].value)
