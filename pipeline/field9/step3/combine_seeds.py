#!/usr/bin/env python3
"""Sum the 10 x 1e8 seed runs per field (step3/runs_s0116_seeds.txt) into one 1e9-photon image per field.
Writes step3/combined/F<f>_s0p116/{output/F<f>_s0p116_sum_e_combined.fits.gz, run.log} so profile_f9.py can read it
(run.log holds 'Photons: <sum launched>' and the diffractionmode line), and lists them in step3/runlist_combined.txt."""
import glob, os, re
import numpy as np
from astropy.io import fits
F9 = "/home/irlab/Desktop/changgon/phosim/pipeline/field9"
runs = [l.split() for l in open(f"{F9}/step3/runs_s0116_seeds.txt") if len(l.split()) == 3]
out = []
for f in range(1, 10):
    rr = [r for r in runs if r[0].startswith(f"F{f}_s0p116_seed")]
    assert len(rr) == 10, (f, len(rr))
    tot = None; L = 0.0; seeds = []
    for n, rd, inst in rr:
        assert open(rd + "/exit_status").read().split()[0] == "0", rd
        log = open(rd + "/run.log").read()
        L += float(re.search(r"^Photons:\s*([0-9.eE+]+)", log, re.M).group(1))
        seeds.append(re.search(r"Random seed:\s*(\d+)", log).group(1))
        d = fits.getdata(glob.glob(rd + "/output/*_e_*.fits.gz")[0]).astype(np.float64)
        tot = d if tot is None else tot + d
    cd = f"{F9}/step3/combined/F{f}_s0p116"; os.makedirs(cd + "/output", exist_ok=True)
    h = fits.Header(); h["NCOMB"] = (10, "sum of 10 PhoSim runs, 1e8 launched each")
    h["SEEDS"] = ",".join(seeds); h["LAUNCHED"] = L; h["PIXSIZE"] = 20.0
    fits.PrimaryHDU(tot.astype(np.float32), header=h).writeto(f"{cd}/output/F{f}_s0p116_sum_e_combined.fits.gz", overwrite=True)
    open(cd + "/run.log", "w").write(f"combined from: {' '.join(r[1] for r in rr)}\nPhotons: {L:.6e}\n"
                                     f"[diffractionmode] Diffraction mode (0=off/1=on):           1\n")
    out.append(f"F{f}_s0p116 {cd} {inst}")
    print(f"F{f}: seeds {','.join(seeds)}, launched {L:.4e}, detected {tot.sum():.6e}")
open(f"{F9}/step3/runlist_combined.txt", "w").write("\n".join(out) + "\n")
