#!/usr/bin/env python3
"""Field9 Step-3 tables from profile_f9.py --json output.
Writes tables/sb_sigma_<tag>.csv: one per sigma, rows = 30 log annuli, columns = F1..F9, value =
counts/(area * detected) [fraction of detected photons per arcsec^2]; and tables/runs_summary.csv
(per run: field, sigma, launched, detected, transmission vs F5 at same sigma, centroid mm, f(6.7"-r_max),
quadrant counts r>100" and their spread).  Also prints plain-text versions.
Usage: make_tables.py PROFILE_JSON [--outdir tables]"""
import argparse, json, os
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("js"); ap.add_argument("--outdir", default="tables"); a = ap.parse_args()
R = json.load(open(a.js)); os.makedirs(a.outdir, exist_ok=True)
tags = {}
for lab, v in R.items():
    tags.setdefault(lab.split("_", 1)[1], {})[v["field"]] = (lab, v)
order = sorted(tags, key=lambda t: -list(tags[t].values())[0][1]["sigma"])
summ = ["label,field,X_deg,Y_deg,sigma_nm,launched,detected,det_over_launched,transmission_rel_F5,"
        "centroid_X_mm,centroid_Y_mm,f_6.7_to_rmax,Qpp,Qmp,Qmm,Qpm,Q_maxminus_min_over_mean,Q_poisson_1sigma_rel"]
for t in order:
    runs = tags[t]; sig = list(runs.values())[0][1]["sigma"] * 1e9
    e = np.array(list(runs.values())[0][1]["edges"])
    cols = [f for f in range(1, 10) if f in runs]
    with open(f"{a.outdir}/sb_sigma_{t}.csv", "w") as fh:
        fh.write(f"# sigma {sig:g} nm (PM=SM=TM), B 1 mm, C 1.3, 480 nm, diffractionmode 1, option-D setup; "
                 f"value = counts/(annulus area x detected photons) [1/arcsec^2]; area = N(pixel centres) x pixel area\n")
        fh.write("r_in_arcsec,r_out_arcsec," + ",".join(f"F{f}" for f in cols) + "\n")
        for i in range(len(e) - 1):
            vals = []
            for f in cols:
                v = runs[f][1]; ar = v["area"][i]
                vals.append(f"{v['cnt'][i]/ar/v['detected']:.4e}" if ar > 0 else "nan")
            fh.write(f"{e[i]:.3f},{e[i+1]:.3f}," + ",".join(vals) + "\n")
    t5 = runs[5][1]["detected"] / runs[5][1]["launched"] if 5 in runs else np.nan
    for f in cols:
        lab, v = runs[f]; q = np.array(list(v["quad"].values())); qm = q.mean()
        summ.append(f"{lab},{f},{v['xy'][0]},{v['xy'][1]},{sig:g},{v['launched']:.4g},{v['detected']:.0f},"
                    f"{v['detected']/v['launched']:.5f},{v['detected']/v['launched']/t5:.4f},{v['Xmm']:.5f},{v['Ymm']:.5f},"
                    f"{v['f67']:.5e}," + ",".join(f"{x:.0f}" for x in q) +
                    f",{(q.max()-q.min())/qm:.4f},{1/np.sqrt(max(qm,1)):.4f}")
open(f"{a.outdir}/runs_summary.csv", "w").write("\n".join(summ) + "\n")
print("\n".join(summ))
