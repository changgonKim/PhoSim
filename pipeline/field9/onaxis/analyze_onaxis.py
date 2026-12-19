#!/usr/bin/env python3
"""On-axis unification: combine R0 seeds, profile all runs, seed checks, tables and summary.
Inputs: onaxis/runs.txt (new runs) + field9 F5 480 nm R0-R3 (reused: step3/runlist_final.txt).
Outputs (pipeline/field9/): tables/sb_onaxis_<case>_<lam>.csv, tables/onaxis_summary.csv,
tables/onaxis_seedcheck.csv, fits/onaxis_<case>_<lam>.fits.gz; onaxis/profiles_onaxis.json, onaxis/runlist_*.txt."""
import glob, json, os, re, shutil, subprocess
import numpy as np
from astropy.io import fits
F9 = "/home/irlab/Desktop/changgon/phosim/pipeline/field9"; O = f"{F9}/onaxis"
PAS = 20 * 0.17189; RMAX = 3608.955
CASES = {"R0": (0.116, 0.001, 1.3), "R1": (0.58, 0.001, 1.3), "R2": (1.16, 0.001, 1.3), "R3": (2.32, 0.001, 1.3),
         "R4": (5.79, 0.001, 1.3), "W": (1.00, 0.046, 3.1), "S": (0.0, None, None)}
BAND = {"R0": 0.1, "R1": 0.5, "R2": 1.0, "R3": 2.0, "R4": 5.0, "W": None, "S": None}
runs = {l.split()[0]: l.split()[1:] for l in open(f"{O}/runs.txt") if len(l.split()) == 3}
# R0 sub-runs used in the sums: seed 2009 at 200 nm was 13% (8 sigma) low -> replaced by seed 2011 (see seed check)
R0SEEDS = {200: [2001, 2002, 2003, 2004, 2005, 2006, 2007, 2008, 2010, 2011], 1000: list(range(2001, 2011))}
for n, (rd, inst) in runs.items():
    assert open(rd + "/exit_status").read().split()[0] == "0", n
# combine R0 seeds (200, 1000 nm)
for lam in (200, 1000):
    n = f"onaxis_R0_{lam}"; rds = [runs[f"{n}_seed{k}"][0] for k in R0SEEDS[lam]]
    tot = None; L = 0.0; seeds = []
    for rd in rds:
        log = open(rd + "/run.log").read()
        L += float(re.search(r"^Photons:\s*([0-9.eE+]+)", log, re.M).group(1))
        seeds.append(re.search(r"Random seed:\s*(\d+)", log).group(1))
        d = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(np.float64)
        tot = d if tot is None else tot + d
    cd = f"{O}/combined/{n}"; os.makedirs(cd + "/output", exist_ok=True)
    h = fits.Header(); h["NCOMB"] = 10; h["SEEDS"] = ",".join(seeds); h["LAUNCHED"] = L; h["PIXSIZE"] = 20.0
    fits.PrimaryHDU(tot.astype(np.float32), header=h).writeto(f"{cd}/output/{n}_sum_e_combined.fits.gz", overwrite=True)
    open(cd + "/run.log", "w").write(f"combined from: {' '.join(rds)}\nPhotons: {L:.6e}\n"
                                     "[diffractionmode] Diffraction mode (0=off/1=on):           1\n")
    runs[n + "_sum"] = [cd, runs[f"{n}_seed2001"][1]]
# reused 480 nm R0-R3 from field9
f9 = {l.split()[0]: l.split()[1:] for l in open(f"{F9}/step3/runlist_final.txt") if l.strip()}
for c, t in (("R0", "s0p116"), ("R1", "s0p58"), ("R2", "s1p16"), ("R3", "s2p32")):
    runs[f"onaxis_{c}_480"] = f9[f"F5_{t}"]
open(f"{O}/runlist_all.txt", "w").write("".join(f"{n} {v[0]} {v[1]}\n" for n, v in sorted(runs.items())))
subprocess.run(["python3", f"{F9}/profile_f9.py", f"{O}/runlist_all.txt", "--outdir", f"{O}/runs_csv",
                "--json", f"{O}/profiles_onaxis.json", "--rmax", str(RMAX)], check=True,
               stdout=open(f"{O}/profile_headers.txt", "w"))
P = json.load(open(f"{O}/profiles_onaxis.json"))

def img(rd): return fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(float)
def radii(n):
    d = img(P[n]["run"]); yy, xx = np.indices(d.shape)
    return d, np.hypot(xx - P[n]["cx"], yy - P[n]["cy"]) * PAS
def frac(n, r0, r1=RMAX):
    d, r = radii(n); return d[(r >= r0) & (r < r1)].sum() / d.sum(), d[(r >= r0) & (r < r1)].sum()

# seed checks: every run of a case vs the median of the case (single cases: seeds 1000/2001[/2002];
# R0: the 10+ seed sub-runs). Metric: f(6.7"-3609") at 200/480 nm, f(30"-3609") at 1000 nm (the diffraction core
# reaches ~7.5" there). Flag: |rel. diff| > 5%. Sub-pixel centroids from profile_f9.py.
chk = ["case,lambda_nm,run,seed,metric,value,case_median,rel_diff,poisson_1sigma,flag"]; FLAGGED = set()
groups = {}
for n in P:
    m = re.fullmatch(r"onaxis_(\w+?)_(\d+)(?:_seed(\d+))?", n)
    if not m or m.group(2) not in ("200", "480", "1000"): continue
    if m.group(2) == "480" and m.group(1) in ("R0", "R1", "R2", "R3"): continue          # reused field9 runs
    groups.setdefault((m.group(1), int(m.group(2))), []).append((n, int(m.group(3) or 1000)))
for (c, lam), lst in sorted(groups.items()):
    r0 = 30 if lam == 1000 else 6.7
    vals = [(n, sd) + frac(n, r0) for n, sd in sorted(lst, key=lambda t: t[1])]
    med = np.median([v[2] for v in vals])
    for n, sd, f, cnt in vals:
        rel = f / med - 1 if med > 0 else np.nan; ps = 1 / np.sqrt(max(cnt, 1))
        fl = bool(med > 0 and abs(rel) > 0.05)
        if fl: FLAGGED.add(n)
        chk.append(f"{c},{lam},{n},{sd},f({r0}-3609),{f:.5e},{med:.5e},{rel:+.4f},{ps:.4f},{'FLAG' if fl else ''}")
os.makedirs(f"{F9}/tables", exist_ok=True)
open(f"{F9}/tables/onaxis_seedcheck.csv", "w").write("\n".join(chk) + "\n")

# chosen run per case: R0 200/1000 = sum of sub-runs; reused 480 R0-R3 = field9; others = seed-1000 run unless
# flagged, then the lowest unflagged seed
CHOSEN = {("R0", 200): "onaxis_R0_200_sum", ("R0", 1000): "onaxis_R0_1000_sum"}
for (c, lam), lst in groups.items():
    if c == "R0": continue
    ok = sorted((sd, n) for n, sd in lst if n not in FLAGGED)
    CHOSEN[(c, lam)] = ok[0][1]
json.dump({f"{k[0]}_{k[1]}": v for k, v in CHOSEN.items()}, open(f"{O}/chosen_runs.json", "w"), indent=1)
# tables, images, summary
summ = ["case,lambda_nm,sigma_band_nm,sigma_tot_nm,B_m,C,launched,detected,det_over_launched,f_6.7_to_3609,f_30_to_3609,"
        "r_wing_stop_smooth_arcsec_(1e-6_beyond),r_wing_stop_smooth_arcsec_(1e-5_beyond),r_outermost_nonzero_pixel_arcsec,run_label,run_dir"]
for c in CASES:
    for lam in (200, 480, 1000):
        n = CHOSEN.get((c, lam), f"onaxis_{c}_{lam}"); v = P[n]; e = np.array(v["edges"]); cnt = np.array(v["cnt"]); A = np.array(v["area"])
        D = v["detected"]
        with np.errstate(invalid="ignore", divide="ignore"): sb = cnt / (A * D)
        s, B, C = CASES[c]
        with open(f"{F9}/tables/sb_onaxis_{c}_{lam}.csv", "w") as fh:
            fh.write(f"# onaxis_{c}_{lam}: F5, {lam} nm, sigma_tot {s} nm on PM/SM/TM" + (f", B {B} m, C {C}" if B else " (smooth)") +
                     f"; field9 option-D setup (cmd_field9_stopD); launched {v['launched']:.4g}, detected {D:.6g}; run {v['run']}\n"
                     "# 20 um pixels, 0.17189 arcsec/um; area = N(pixel centres) x pixel area; sb = counts/(area*detected); nan = no pixel centre\n")
            fh.write("r_in,r_out,counts,area_arcsec2,sb_frac_per_arcsec2\n")
            for i in range(len(cnt)): fh.write(f"{e[i]:.4f},{e[i+1]:.4f},{cnt[i]:.1f},{A[i]:.4f},{sb[i]:.6e}\n")
        src = glob.glob(v["run"] + "/output/*_e_*.fits.gz")[0]; shutil.copy(src, f"{F9}/fits/onaxis_{c}_{lam}.fits.gz")
        f67, _ = frac(n, 6.7); f30, _ = frac(n, 30)
        ws = ["", "", ""]
        if c == "S":
            d, r = radii(n); o = np.argsort(r.ravel()); cum = np.cumsum(d.ravel()[o]); tot = cum[-1]; rs = r.ravel()[o]
            ws = [f"{rs[np.searchsorted(cum, tot*(1-1e-6))]:.2f}", f"{rs[np.searchsorted(cum, tot*(1-1e-5))]:.2f}",
                  f"{r[d > 0].max():.1f}"]
        summ.append(f"{c},{lam},{BAND[c] if BAND[c] is not None else ''},{s},{B if B else ''},{C if C else ''},{v['launched']:.4g},{D:.0f},"
                    f"{D/v['launched']:.5f},{f67:.5e},{f30:.5e},{ws[0]},{ws[1]},{ws[2]},{n},{v['run']}")
open(f"{F9}/tables/onaxis_summary.csv", "w").write("\n".join(summ) + "\n")
print("\n".join(summ)); print(); print("\n".join(chk))
