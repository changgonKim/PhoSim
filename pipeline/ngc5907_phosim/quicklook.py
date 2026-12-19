#!/usr/bin/env python3
"""Quick-look PNG of the five summed NGC 5907 images (asinh stretch, 4x4 binned), and s2p0 - smooth."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
H = "/home/irlab/Desktop/changgon/phosim/pipeline/ngc5907_phosim"; C = ["smooth", "s0p1", "s0p5", "s1p0", "s2p0"]
def b(d, k=4): ny, nx = (d.shape[0] // k) * k, (d.shape[1] // k) * k; return d[:ny, :nx].reshape(ny // k, k, nx // k, k).sum((1, 3))
im = {c: b(fits.getdata(f"{H}/fits/ngc5907_{c}.fits.gz").astype(float)) for c in C}
fig, ax = plt.subplots(2, 3, figsize=(15, 8))
for a, c in zip(ax.flat, C + ["s2p0 - smooth"]):
    d = im["s2p0"] - im["smooth"] if c.startswith("s2p0 -") else im[c]
    a.imshow(np.arcsinh(d / 2.0), origin="lower", cmap="gray_r", vmin=0, vmax=8); a.set_title(c); a.set_xticks([]); a.set_yticks([])
fig.suptitle("NGC 5907, MESSIER option D, 480 nm, 2.3e9 photons per case (4x4 binned, asinh; x = RA, parity flipped)")
fig.tight_layout(); fig.savefig(f"{H}/figs/quicklook_ngc5907.png", dpi=80); print("ok")
