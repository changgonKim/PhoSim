#!/usr/bin/env python3
"""pupilscreen.fits for PhoSim v6.3.1 with a finer pupil sampling (a generalisation of pipeline/field9/stopD/make_pupilscreen.py).
Usage: make_pupilscreen_fine.py OUT.fits FACTOR      (FACTOR 1 = the option-D screen, 2 = 2x finer, 4 = 4x finer)
PhoSim (atmosphere off, pupilscreen mode): 512^2 screen (SCREEN_SIZE = 1024/ATM_RESAMPLE, parameters.h:23,34), filled from
the 1024^2 file through Screen::downsample (screen.cpp:45-56, row stride 512 instead of 1024), FFT'd, |FFT|^2 sampled per
photon; kick per screen pixel = PSCALE*1e-3*lambda/(512*20*PADDING) (photonmanipulate.cpp:124-125; fine_sizeperpixel = 20,
atmospheresetup.cpp:105). Header keywords are read by card position: 9 = datamax, 10 = padding, 11 = scale
(photonmanipulate.cpp:1472-1476).
Pupil: a 400 mm circle, D_px = 16*FACTOR screen pixels across (pixel = 400/D_px mm). For the kick to correspond to a 400 mm
pupil: PSCALE = PADDING*D_px/20 (PADDING kept at 32; FACTOR 1 gives 25.6, as before).
Maximum kick along x or y = 256 pixels = (D_px/2) lambda/D; angular step = lambda/D / (512/D_px)."""
import sys
import numpy as np
from astropy.io import fits
N = 512; pad = 32.0; f = int(sys.argv[2]); Dpx = 16 * f; Rpx = Dpx / 2
ii, jj = np.indices((N, N))
M = (((ii - 255.5) ** 2 + (jj - 255.5) ** 2) < Rpx ** 2).astype(float)
newf = M.ravel()
P = np.zeros(N * N + 256)
for q in range(N * N):
    P[q + 256] = 4 * newf[q] - P[q]
F = np.zeros(1024 * 1024)
F[0:2 * len(P):2] = P / 2; F[1:2 * len(P):2] = P / 2
Fd = F.astype(np.float32); new = np.zeros((N, N))
for k in range(2):
    for l in range(2):
        new += 0.25 * Fd[(2 * ii + k) * N + (2 * jj + l)]
print(f"factor {f}: D_px {Dpx}, pupil pixels {int(M.sum())} (ideal {np.pi*Rpx**2:.1f}), max|emulated - mask| {np.abs(new - M).max():.2e}, max|F| {np.abs(F).max():.0f}")
h = fits.Header(); h["FILLER1"] = 0; h["FILLER2"] = 0; h["FILLER3"] = 0
h["DATAMAX"] = (1.0, "card 9: amplitude normalisation"); h["PADDING"] = (pad, "card 10")
h["PSCALE"] = (pad * Dpx / 20.0, "card 11: = PADDING*D_px/20 for a 400 mm pupil")
h["PUPILDPX"] = (Dpx, "pupil diameter in 512-grid screen pixels")
fits.PrimaryHDU(F.reshape(1024, 1024).astype(np.float32), header=h).writeto(sys.argv[1], overwrite=True)
c = fits.getheader(sys.argv[1]).cards
print("  cards", [(n, c[n - 1].keyword, c[n - 1].value) for n in (9, 10, 11)])
np.save(sys.argv[1].replace(".fits", "_mask.npy"), M.astype(np.uint8))
