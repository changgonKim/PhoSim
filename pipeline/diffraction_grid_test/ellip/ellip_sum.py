#!/usr/bin/env python3
"""Check the 10 deep runs with the ELLIPTICAL 4x screen and sum them (copy of ../deep/deep_sum.py; the reference is the
circular scr4x_deep sum, 2.84e8 launched).
Per run: exit status, launched (run.log), detected/launched, peak, centroid and psfmetrics core values; compared with the
median of the 10 and with the circular scr4x_deep sum. Flag: det/launched off the median by > 0.5%,
centroid off by > 0.1 px, peak/detected off by > 5%, or FWHM/EE off by > 5%.
Sum (runs not listed in rejected.txt) -> ../../validation_stopD/phosim_psf_600nm_scr4x_ellip_deep.fits.gz, header of the first run
plus NSUM/SEEDS/LAUNCHED/HISTORY. Writes ellip_check.csv, ellip_metrics.txt."""
import glob, os, re, sys
import numpy as np
from astropy.io import fits
sys.path.insert(0, "/home/irlab/Desktop/changgon/phosim/pipeline"); from psfmetrics import metrics
D = os.path.dirname(os.path.abspath(__file__)); V = "/home/irlab/Desktop/changgon/phosim/pipeline/validation_stopD"; PX = 0.193671875
rej = set(l.split()[0] for l in open(f"{D}/rejected.txt")) if os.path.exists(f"{D}/rejected.txt") else set()
runs = sorted(l.split() for l in open(f"{D}/runs.txt"))
K = ("fwhm_x", "fwhm_y", "ee50", "ee80", "ee90")
info = {}
for n, rd in runs:
    st = open(rd + "/exit_status").read().split(); lg = open(rd + "/run.log").read()
    L = float(re.search(r"^Photons:\s*([0-9.eE+]+)", lg, re.M).group(1)); seed = re.search(r"Random seed:\s*(\d+)", lg).group(1)
    f = glob.glob(rd + "/output/*_e_*.fits.gz")[0]; d = fits.getdata(f).astype(float); m = metrics(d)
    info[n] = dict(rd=rd, f=f, exit=st[0], sec=int(st[1]), L=L, seed=seed, det=d.sum(), frac=d.sum() / L, peak=d.max(),
                   pk_rel=d.max() / d.sum(), **{k: m[k] for k in ("cx", "cy") + K})
ref = fits.getdata(f"{V}/phosim_psf_600nm_scr4x_deep.fits.gz").astype(float); mr = metrics(ref)
use = [n for n, _ in runs if n not in rej]
med = {k: np.median([info[n][k] for n in use]) for k in ("frac", "pk_rel", "cx", "cy") + K}
rows = ["run,seed,exit,wall_s,launched,detected,det_frac,peak,peak_over_det,cx,cy,fwhm_x_um,fwhm_y_um,ee50_um,ee80_um,ee90_um,flag"]; flagged = []
for n, _ in runs:
    i = info[n]; why = []
    if i["exit"] != "0": why.append("exit")
    if abs(i["frac"] / med["frac"] - 1) > 0.005: why.append("detfrac")
    if abs(i["cx"] - med["cx"]) > 0.1 or abs(i["cy"] - med["cy"]) > 0.1: why.append("centroid")
    if abs(i["pk_rel"] / med["pk_rel"] - 1) > 0.05: why.append("peak")
    for k in K:
        if abs(i[k] / med[k] - 1) > 0.05: why.append(k)
    if why and n not in rej: flagged.append(n)
    rows.append(f"{n},{i['seed']},{i['exit']},{i['sec']},{i['L']:.4e},{i['det']:.0f},{i['frac']:.5f},{i['peak']:.0f},{i['pk_rel']:.5e},"
                f"{i['cx']:.3f},{i['cy']:.3f}," + ",".join(f"{i[k]*PX:.4f}" for k in K) + "," + ("|".join(why) + (" (rejected)" if n in rej else "")))
rows.append(f"scr4x_deep_reference,3001-3010,0,0,2.8400e+08,{ref.sum():.0f},{ref.sum()/2.84e8:.5f},{ref.max():.0f},{ref.max()/ref.sum():.5e},"
            f"{mr['cx']:.3f},{mr['cy']:.3f}," + ",".join(f"{mr[k]*PX:.4f}" for k in K) + ",reference")
open(f"{D}/ellip_check.csv", "w").write("\n".join(rows) + "\n"); print("\n".join(rows)); print("FLAGGED:", flagged or "none")
if len(sys.argv) > 1 and sys.argv[1] == "sum":
    assert not flagged, flagged
    tot = None; L = 0; seeds = []
    for n in use:
        d = fits.getdata(info[n]["f"]).astype(np.float64); tot = d if tot is None else tot + d; L += info[n]["L"]; seeds.append(info[n]["seed"])
    h = fits.getheader(info[use[0]]["f"]).copy()
    h["NSUM"] = (len(use), "number of PhoSim runs summed"); h["SEEDS"] = (",".join(seeds), "random seeds of the summed runs")
    h["LAUNCHED"] = (L, "photons launched, sum of runs"); h["DETECTED"] = (float(tot.sum()), "electrons in the summed image")
    h["HISTORY"] = "Sum of 10 PhoSim v6.3.1 runs (2.84e7 launched each, seeds 3001-3010); header of the first run kept."
    h["HISTORY"] = "Option D, 600 nm, elliptical 4x screen 417.0x390.7 mm, smooth; diffraction_grid_test/ellip/ellip_sum.py"
    out = f"{V}/phosim_psf_600nm_scr4x_ellip_deep.fits.gz"
    data = tot.astype(np.int32) if np.all(tot == np.round(tot)) and tot.max() < 2**31 else tot.astype(np.float32)
    fits.PrimaryHDU(data, header=h).writeto(out, overwrite=True)
    m = metrics(tot)
    L2 = ["                     scr4x_deep (circle)   scr4x_ellip_deep",
          f"launched             2.84e8             {L:.3e}", f"detected             {ref.sum():.4e}         {tot.sum():.4e}",
          f"det/launched         {ref.sum()/2.84e8:.4f}             {tot.sum()/L:.4f}",
          f"peak                 {ref.max():.0f}              {tot.max():.0f}",
          f"peak/detected        {ref.max()/ref.sum():.4e}         {tot.max()/tot.sum():.4e}",
          f"centroid (px)        {mr['cx']:.3f}, {mr['cy']:.3f}   {m['cx']:.3f}, {m['cy']:.3f}"]
    for k in K: L2.append(f"{k:20s} {mr[k]*PX:.4f} um ({mr[k]:.3f} px)  {m[k]*PX:.4f} um ({m[k]:.3f} px)")
    sc = {k: np.std([info[n][k] for n in use], ddof=1) * PX for k in K}
    L2.append("run-to-run std (um, 1e7 det each): " + ", ".join(f"{k} {sc[k]:.4f}" for k in K))
    L2.append(f"file {out} ({os.path.getsize(out)/1e6:.1f} MB), dtype {data.dtype}")
    open(f"{D}/ellip_metrics.txt", "w").write("\n".join(L2) + "\n"); print("\n".join(L2))
