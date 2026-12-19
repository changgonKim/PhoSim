#!/usr/bin/env python3
"""NGC 5907 step 2/3: seed check of every sub-run, then sum per case.
Scattered-light metric per sub-run: for the 20 brightest catalog stars at least 320" from the chip edges,
  S = sum of counts at 20"-300" from the star  /  sum of counts within 10"   (all 20 stars together).
For each case, every sub-run is compared with the median of the other sub-runs of that case:
  flagged if |S/S_others - 1| > 5% and the difference exceeds 3 sigma (Poisson of the annulus counts).
(The 'smooth' case has no roughness scattering; its S measures diffraction and other light only.)
Usage: check_combine.py check            -> seedcheck.csv, prints flagged sub-runs
       check_combine.py combine WCS_JSON -> fits/ngc5907_<case>.fits.gz (sum of the sub-runs in runs.txt that are
                                            not listed in rejected.txt), electrons per pixel, with header + WCS"""
import csv, glob, json, os, re, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
H = os.path.dirname(os.path.abspath(__file__)); PAS = 20 * 0.17189
CASES = {"smooth": (0.0, None), "s0p1": (1.16e-10, 0.1), "s0p5": (5.8e-10, 0.5), "s1p0": (1.16e-9, 1.0), "s2p0": (2.32e-9, 2.0)}
runs = [l.split() for l in open(f"{H}/runs.txt") if len(l.split()) == 3]
rej = set(l.split()[0] for l in open(f"{H}/rejected.txt")) if os.path.exists(f"{H}/rejected.txt") else set()

def wcs_from(js):
    cw = json.load(open(js)); w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = cw["crval"]; w.wcs.crpix = cw["crpix"]; w.wcs.cd = np.array(cw["cd"]); return w, cw
def img(rd): return fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(np.float64)
def log(rd): return open(rd + "/run.log").read()

if sys.argv[1] == "check":
    w, cw = wcs_from(f"{H}/logs/wcs_test1e7.json")
    st = [r for r in csv.DictReader(l for l in open(f"{H}/scene/stars_gaia_dr3.csv") if not l.startswith("#"))]
    g = np.array([float(r["g"]) for r in st]); x, y = w.world_to_pixel_values(np.array([float(r["ra"]) for r in st]), np.array([float(r["dec"]) for r in st]))
    m = 320 / PAS; ok = (x > m) & (x < cw["nx"] - 1 - m) & (y > m) & (y < cw["ny"] - 1 - m)
    idx = np.where(ok)[0][np.argsort(g[ok])[:20]]
    ny, nx = cw["ny"], cw["nx"]; yy, xx = np.indices((ny, nx))
    core = np.zeros((ny, nx), bool); ann = np.zeros((ny, nx), bool)
    for i in idx:
        r = np.hypot(xx - x[i], yy - y[i]) * PAS; core |= r < 10; ann |= (r >= 20) & (r < 300)
    ann &= ~core
    res = {}
    for n, rd, inst in runs:
        if open(rd + "/exit_status").read().split()[0] != "0": res[n] = None; continue
        d = img(rd); res[n] = (d[ann].sum(), d[core].sum())
    rows = ["subrun,case,seed,annulus_counts,core_counts,S,S_median_others,rel_diff,sigma_rel,flag"]; flagged = []
    for c in CASES:
        ns = [n for n, rd, inst in runs if n.startswith(f"ngc_{c}_seed") and n not in rej]
        for n in ns:
            if res[n] is None: rows.append(f"{n},{c},,,,,,,,FAILED"); flagged.append(n); continue
            a, k = res[n]; S = a / k
            oth = [res[o][0] / res[o][1] for o in ns if o != n and res[o] is not None]; So = np.median(oth)
            rel = S / So - 1; sg = 1 / np.sqrt(max(a, 1))
            f = abs(rel) > 0.05 and abs(rel) > 3 * sg
            if f: flagged.append(n)
            rows.append(f"{n},{c},{n.split('seed')[1]},{a:.0f},{k:.0f},{S:.5e},{So:.5e},{rel:+.4f},{sg:.4f},{'FLAG' if f else ''}")
    open(f"{H}/seedcheck.csv", "w").write("\n".join(rows) + "\n")
    print("stars used (g):", np.round(g[idx], 2).tolist()); print("\n".join(rows)); print("FLAGGED:", " ".join(flagged) if flagged else "none")

elif sys.argv[1] == "combine":
    w, cw = wcs_from(sys.argv[2]); os.makedirs(f"{H}/fits", exist_ok=True)
    for c, (s, band) in CASES.items():
        sel = [(n, rd) for n, rd, inst in runs if n.startswith(f"ngc_{c}_seed") and n not in rej]
        tot = None; L = 0.0; seeds = []; tsum = 0
        for n, rd in sel:
            assert open(rd + "/exit_status").read().split()[0] == "0", n
            lg = log(rd); L += float(re.search(r"^Photons:\s*([0-9.eE+]+)", lg, re.M).group(1))
            seeds.append(re.search(r"Random seed:\s*(\d+)", lg).group(1)); tsum += int(open(rd + "/exit_status").read().split()[1])
            d = img(rd); tot = d if tot is None else tot + d
        h = w.to_header()
        for k in ("PC1_1", "PC1_2", "PC2_1", "PC2_2", "CDELT1", "CDELT2"): h.remove(k, ignore_missing=True)
        h["CD1_1"], h["CD1_2"], h["CD2_1"], h["CD2_2"] = cw["cd"][0][0], cw["cd"][0][1], cw["cd"][1][0], cw["cd"][1][1]
        h["BUNIT"] = ("electron", "electrons per pixel (sum of sub-runs)")
        h["CASE"] = (c, "smooth = no roughness scattering (sigma 0 on all mirrors)")
        h["SIGBAND"] = (band if band is not None else 0.0, "sigma_band [nm], 1-500/mm")
        h["SIGTOT"] = (s * 1e9, "sigma_tot [nm] given to PhoSim, same on PM/SM/TM")
        h["ROUGH_B"] = (0.001, "B [m]"); h["ROUGH_C"] = (1.3, "C")
        h["LAMBDA"] = (480.0, "nm, monochromatic"); h["LAUNCHED"] = (L, "photons launched (sum)")
        h["NSUB"] = (len(sel), "number of 1e8-photon PhoSim sub-runs summed")
        h["SEEDS"] = ",".join(seeds); h["CPUSEC"] = (tsum, "sum of sub-run wall times [s]")
        h["PIXSCALE"] = (3.4378, "arcsec/pixel (20 um, 0.17189 arcsec/um)"); h["PIXSIZE"] = (20.0, "um")
        h["PHOSIM"] = "v6.3.1 (9aa8767), MESSIER option D (cmd_field9_stopD)"
        h["COMMENT"] = "WCS fitted to Gaia DR3 stars in a PhoSim test image (TAN, rms ~0.35 px); image parity is flipped"
        fits.PrimaryHDU(tot.astype(np.float32), header=h).writeto(f"{H}/fits/ngc5907_{c}.fits.gz", overwrite=True)
        print(c, len(sel), f"launched {L:.4e}", f"detected {tot.sum():.4e}", f"wall {tsum} s",
              f"size {os.path.getsize(f'{H}/fits/ngc5907_{c}.fits.gz')/1e6:.1f} MB")
