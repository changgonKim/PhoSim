#!/usr/bin/env python
"""Run per-field PhoSim simulations (one field per run, chip at (0,0), image surface slid in-plane).

Usage: field_pass.py --shifts IN.json --out OUT.json --name NAME --pix UM --npix N
                     --command FILE [--fields 1,2,...] [--c MM] [--radii PM SM TM Det]
                     [--recentre PX]
IN.json: {"<field>": [a_mm, b_mm], ...}. For every field: make_field.py -> run_phosim.sh
--foreground --no-events -> measure centroid offset. If --recentre is given and the offset
exceeds it (px), the shift is corrected once (spot_new = spot_old - (a,b), measured) and re-run.
OUT.json collects per field: shifts used, run dir, offset, PSF metrics.
"""
import argparse, json, os, subprocess, sys, glob, time
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import summarize as S

PIPE = os.path.dirname(os.path.abspath(__file__))
PY = "/home/irlab/.pyenv/versions/phosim/bin/python"
RUNS = "/home/irlab/Desktop/changgon/phosim/runs"

ap = argparse.ArgumentParser()
ap.add_argument("--shifts", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--name", required=True); ap.add_argument("--pix", type=float, required=True)
ap.add_argument("--npix", type=int, default=1024); ap.add_argument("--command", required=True)
ap.add_argument("--fields", default="1,2,3,4,5,6,7,8,9"); ap.add_argument("--c", type=float, default=0.0)
ap.add_argument("--radii", type=float, nargs=4); ap.add_argument("--recentre", type=float)
ap.add_argument("--det", type=float)
a = ap.parse_args()
shifts = {int(k): v for k, v in json.load(open(a.shifts)).items()}
results = json.load(open(a.out)) if os.path.exists(a.out) else {}


def run(field, sa, sb, tag):
    inst = f"9field_{a.name}_F{field}"
    cmd = [PY, f"{PIPE}/make_field.py", "--field", str(field), "--a", repr(sa), "--b", repr(sb),
           "--c", repr(a.c), "--name", inst, "--pix", repr(a.pix), "--npix", str(a.npix)]
    if a.radii: cmd += ["--radii"] + [repr(r) for r in a.radii]
    if a.det is not None: cmd += ["--det", repr(a.det)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    t0 = time.time()
    subprocess.run([f"{PIPE}/run_phosim.sh", f"examples/star_CK_9field_F{field}", "-c", a.command,
                    "-i", f"CK_messier_XYpol_3mirror_v0.5_6thorder_{inst}", "--no-events", "--foreground",
                    "--tag", tag], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rd = os.path.realpath(f"{RUNS}/latest")
    rc = open(f"{rd}/exit_status").read().split()
    f = glob.glob(f"{rd}/output/*_e_*.fits.gz")
    if not f:
        return dict(run=rd, exit=rc[0], elapsed=float(rc[1]), empty=True)
    d = fits.getdata(f[0]).astype(float)
    if d.sum() <= 0:
        return dict(run=rd, exit=rc[0], elapsed=float(rc[1]), empty=True)
    r = S.analyze(d); ny, nx = d.shape
    dx, dy = r["centroid"][0] - (nx - 1) / 2, r["centroid"][1] - (ny - 1) / 2
    return dict(run=rd, exit=rc[0], elapsed=float(rc[1]), wall=time.time() - t0, empty=False,
                a=sa, b=sb, c=a.c, dx_px=dx, dy_px=dy, fwhm=r["fwhm_profile"], fwhm_mom=r["fwhm_moments"],
                ee50=r["ee50"], ee80=r["ee80"], peak=r["max"], total=r["sum"], ee_frac=r["ee_frac_of_image"])


for fld in [int(x) for x in a.fields.split(",")]:
    sa, sb = shifts[fld]
    res = run(fld, sa, sb, f"{a.name}_F{fld}")
    tries = [res]
    if a.recentre is not None and not res["empty"] and max(abs(res["dx_px"]), abs(res["dy_px"])) > a.recentre:
        sa2 = sa + res["dx_px"] * a.pix / 1000.0  # spot moves by -shift
        sb2 = sb + res["dy_px"] * a.pix / 1000.0
        res = run(fld, sa2, sb2, f"{a.name}_F{fld}_rc")
        tries.append(res)
    res["tries"] = len(tries)
    res["first"] = {k: tries[0].get(k) for k in ("run", "dx_px", "dy_px", "a", "b")}
    results[str(fld)] = res
    json.dump(results, open(a.out, "w"), indent=1)
    if res["empty"]:
        print(f"F{fld}: EMPTY image ({res['run']})", flush=True)
    else:
        print(f"F{fld}: off ({res['dx_px']:+.2f},{res['dy_px']:+.2f}) px  FWHM {res['fwhm']:.2f}  "
              f"EE80 {res['ee80']:.2f} px  total {res['total']:.4g}  tries {len(tries)}  {res['elapsed']:.0f}s", flush=True)
