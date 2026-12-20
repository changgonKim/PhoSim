#!/usr/bin/env python3
"""Measure the option-D 600 nm PSFs (and, for reference, the old-setup A and B' F5 600 nm images) with pipeline/psfmetrics.py;
copy the option-D images to phosim_psf_600nm.fits.gz / phosim_psf_600nm_seed2.fits.gz; write metrics_600nm.csv and .json.
Lengths: px and um (0.193671875 um/px). EE radii about the centroid, normalised to the total flux in the 1024 x 1024 image."""
import glob, json, shutil, sys
import numpy as np
from astropy.io import fits
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline"); from psfmetrics import metrics
V = "/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD"; R = "/home/irlab/Desktop/changgon/phosim/runs/"; PX = 0.193671875
runs = dict(l.split() for l in open(f"{V}/runs.txt"))
items = [("optionD_seed1000", runs["val600_seed1000"], "phosim_psf_600nm.fits.gz"),
         ("optionD_seed2001", runs["val600_seed2001"], "phosim_psf_600nm_seed2.fits.gz"),
         ("old_A_F5", R + "20261112_002357_CK_messier_XYpol_3mirror_v0.5_6thorder_9field_A_F5_A_F5", None),
         ("old_Bp_F5", R + "20261112_011540_CK_messier_XYpol_3mirror_v0.5_6thorder_9field_Bp_F5_Bp_F5", None)]
rows = ["image,total_counts,peak,cx_px,cy_px,dx_from_centre_um,dy_from_centre_um,fwhm_x_px,fwhm_y_px,ee50_px,ee80_px,ee90_px,"
        "fwhm_x_um,fwhm_y_um,ee50_um,ee80_um,ee90_um,run"]; out = {}
for name, rd, dst in items:
    f = glob.glob(rd + "/output/*_e_*.fits.gz")[0]; d = fits.getdata(f).astype(float); m = metrics(d)
    if dst: shutil.copy(f, f"{V}/{dst}")
    n = d.shape[0]; c0 = (n - 1) / 2
    out[name] = dict(m, total=d.sum(), peak=d.max(), run=rd)
    rows.append(f"{name},{d.sum():.0f},{d.max():.0f},{m['cx']:.3f},{m['cy']:.3f},{(m['cx']-c0)*PX:+.3f},{(m['cy']-c0)*PX:+.3f},"
                + ",".join(f"{m[k]:.3f}" for k in ("fwhm_x", "fwhm_y", "ee50", "ee80", "ee90")) + ","
                + ",".join(f"{m[k]*PX:.3f}" for k in ("fwhm_x", "fwhm_y", "ee50", "ee80", "ee90")) + f",{rd}")
open(f"{V}/metrics_600nm.csv", "w").write("\n".join(rows) + "\n"); json.dump(out, open(f"{V}/metrics_600nm.json", "w"))
print("\n".join(rows))
