#!/usr/bin/env python3
"""Per-mirror tables from profile_f9.py --json output (F5 only).
Writes ../tables/sb_permirror_<mirror>_<lam>.csv: 30 log annuli 0.5"-r_max (r_max 3608.955", as field9),
columns r_in, r_out [arcsec], counts, area_arcsec2, sb = counts/(area*detected) [fraction of detected / arcsec^2].
Also ../tables/permirror_summary.csv. Usage: make_permirror_tables.py PROFILE_JSON"""
import json, sys
import numpy as np
R = json.load(open(sys.argv[1])); T = "/home/irlab/Desktop/changgon/phosim/pipeline/field9/tables"
summ = ["label,mirror,lambda_nm,sigma_tot_m,launched,detected,det_over_launched,f_6.7_to_rmax,"
        "f_annuli_rin_ge_30arcsec,f_annuli_rin_ge_100arcsec,Qpp,Qmp,Qmm,Qpm"]
for lab, v in sorted(R.items()):
    _, m, lam = lab.split("_")
    e = np.array(v["edges"]); c = np.array(v["cnt"]); A = np.array(v["area"]); D = v["detected"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sb = c / (A * D)
    with open(f"{T}/sb_permirror_{m}_{lam}.csv", "w") as fh:
        fh.write(f"# {lab}: field F5 (0,0) deg, lambda {lam} nm, sigma_tot 1.158e-9 m on {m} only (others 0), B 1 mm, C 1.3; "
                 f"option-D setup (cmd_field9_stopD); launched {v['launched']:.4g}, detected {D:.6g}; run {v['run']}\n"
                 f"# 20 um pixels, 0.17189 arcsec/um; area = N(pixel centres) x pixel area; sb = counts/(area*detected); "
                 f"nan = no pixel centre in annulus\n")
        fh.write("r_in,r_out,counts,area_arcsec2,sb_frac_per_arcsec2\n")
        for i in range(len(c)):
            fh.write(f"{e[i]:.4f},{e[i+1]:.4f},{c[i]:.1f},{A[i]:.4f},{sb[i]:.6e}\n")
    # fractions in annuli whose inner edge is >= 30" or >= 100" (annulus-edge, not exact radius)
    def frac(r0): return c[e[:-1] >= r0].sum() / D
    q = v["quad"]
    summ.append(f"{lab},{m},{lam},1.158e-9,{v['launched']:.4g},{D:.0f},{D/v['launched']:.5f},{v['f67']:.5e},"
                f"{frac(30):.5e},{frac(100):.5e},{q['Q++']:.0f},{q['Q-+']:.0f},{q['Q--']:.0f},{q['Q+-']:.0f}")
    print(summ[-1])
open(f"{T}/permirror_summary.csv", "w").write("\n".join(summ) + "\n")
