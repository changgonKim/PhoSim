#!/usr/bin/env python3
"""Compare PhoSim v6.3.1 second-kick samplers (native radial hffunc vs pupilscreen 2D) with an ideal Airy
pattern for D = 400 mm.  Units: kick angle in lambda/D. Emulates telescopesetup.cpp:1211-1245 and
photonmanipulate.cpp:97-145 from the same focal screen."""
import numpy as np
from scipy.special import j1
N = 512; pad = 32
ii, jj = np.indices((N, N))
M = (((ii - 255.5) ** 2 + (jj - 255.5) ** 2) < 64).astype(float)
F = np.abs(np.fft.fft2(M)) ** 2
fs = np.zeros_like(F)
fs[(ii + N // 2) % N, (jj + N // 2) % N] = F          # focalscreen[ix][jx] = |FFT[i][j]|^2
pixLD = 1 / 32.0                                          # one screen pixel = lambda/(64R) = (1/32) lambda/D
rng = np.random.default_rng(1); n = 2_000_000
# native radial
rad = np.sqrt((ii - (N // 2 + 1)) ** 2 + (jj - (N // 2 + 1)) ** 2).astype(int)
h = np.bincount(rad.ravel(), weights=fs.ravel(), minlength=2 * N)[:2 * N]
hn = np.bincount(rad.ravel(), minlength=2 * N)[:2 * N]
h = np.where(hn > 0, h / np.maximum(hn, 1) * np.arange(2 * N), 0); c = np.cumsum(h / h.sum())
idx = np.searchsorted(c, rng.random(n))                  # find(): first index with cum >= r (approx.)
rn = idx * pixLD
# pupilscreen 2D
cum = np.cumsum(fs.ravel() / fs.sum()); k = np.searchsorted(cum, rng.random(n), side="right")
r2 = np.hypot(k // N - N // 2, k % N - N // 2) * pixLD
# ideal Airy: EE(v) = 1 - J0^2 - J1^2, v = pi * theta/(lambda/D)
from scipy.special import j0
th = np.linspace(1e-4, 20, 200001); EE = 1 - j0(np.pi * th) ** 2 - j1(np.pi * th) ** 2
def q(r, p): return np.quantile(r, p)
print("radius containing fraction p, in lambda/D   (native radial | pupilscreen 2D | ideal Airy)")
for p in (0.3, 0.5, 0.8, 0.9, 0.95):
    print(f"p={p:.2f}: {q(rn,p):.4f} | {q(r2,p):.4f} | {np.interp(p, EE, th):.4f}")
for t in (5, 10, 20):
    print(f"fraction beyond {t} lambda/D: {np.mean(rn>t):.4e} | {np.mean(r2>t):.4e} | {1-np.interp(t, th, EE):.4e}")
