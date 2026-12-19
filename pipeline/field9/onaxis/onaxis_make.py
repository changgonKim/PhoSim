#!/usr/bin/env python3
"""On-axis unification copy (pipeline/field9/onaxis): identical to permirror_make.py except OUT.
Per-mirror roughness copy of field9_make.py: separate sigma on PM/SM/TM (--sigma-pm/--sigma-sm/--sigma-tm)
and wavelength --lam (nm; optics band lam-1..lam+1 nm, SED ../sky/sed_mono<lam>.txt, as in wing_lam).
Original docstring follows.
Make one PhoSim v6.3 instrument dir + one-star catalog for the field9 runs (480 nm).

Base files: pipeline/wing480/inst/w480_s0 (optics band 0.479-0.481, rough_*.txt, sensor),
perturbation from the master v5 model (unshifted image surface), read only.
The chip stays at the image-surface origin; the image surface is slid in its own plane by
(a, b) mm (same method as pipeline/make_field.py), so the star lands at the chip centre.
Zemax-frame image position of the spot = -(a + dx*pix, b + dy*pix)  (PhoSim image is
rotated 180 deg w.r.t. Zemax).

Usage: field9_make.py --field N --name NAME --sigma S_m [--pix UM --npix N]
                      [--radii PM SM TM Det] [--vistime T] [--shifts JSON]
Writes pipeline/field9/inst/NAME/ and pipeline/field9/cat/NAME. Never touches source dirs.
"""
import argparse, json, math, os, shutil

PIPE = "/home/irlab/Desktop/changgon/phosim/pipeline"
BASE = f"{PIPE}/wing480/inst/w480_s0"
MASTER_PERT = ("/home/irlab/Desktop/changgon/phosim/phosim-github/phosim_release/data/"
               "CK_messier_XYpol_3mirror_v0.5_6thorder/perturbation.txt")
OUT = f"{PIPE}/field9/onaxis"
FIELDS = {1: (-2.25, .75), 2: (0, .75), 3: (2.25, .75), 4: (-2.25, 0), 5: (0, 0),
          6: (2.25, 0), 7: (-2.25, -.75), 8: (0, -.75), 9: (2.25, -.75)}

ap = argparse.ArgumentParser()
ap.add_argument("--field", type=int, required=True); ap.add_argument("--name", required=True)
ap.add_argument("--sigma-pm", type=float, required=True); ap.add_argument("--sigma-sm", type=float, required=True)
ap.add_argument("--sigma-tm", type=float, required=True); ap.add_argument("--lam", type=int, default=480, help="nm")
ap.add_argument("--B", type=float, default=0.001); ap.add_argument("--C", type=float, default=1.3)
ap.add_argument("--pix", type=float, default=20.0); ap.add_argument("--npix", type=int, default=2100)
ap.add_argument("--radii", type=float, nargs=4)
ap.add_argument("--vistime", type=float, default=2.75e6)
ap.add_argument("--shifts", default=f"{PIPE}/fields/shifts_A600_final.json")
ap.add_argument("--ab", type=float, nargs=2, help="override in-plane shift (a b) mm")
ap.add_argument("--xy", type=float, nargs=2, help="override field (X Y) deg (EFL check); needs --ab")
a = ap.parse_args()
if a.xy: FIELDS[a.field] = tuple(a.xy)

dst = f"{OUT}/inst/{a.name}"
if os.path.exists(dst):
    shutil.rmtree(dst)                     # only ever our own pipeline/field9/inst/<name>
shutil.copytree(BASE, dst)

# optics: radii (optional)
L = open(f"{dst}/optics_0.txt").read().split("\n")
if a.radii:
    for nm, rad in zip(["PM", "SM", "TM", "Det"], a.radii):
        for j, l in enumerate(L):
            t = l.split()
            if t and t[0] == nm:
                t[4] = repr(rad); L[j] = "\t".join(t)
L[0] = L[0].replace("0.479 0.481 0.48", f"{(a.lam-1)/1000:g} {(a.lam+1)/1000:g} {a.lam/1000:g}")
assert L[0].split()[2:5] == [f"{(a.lam-1)/1000:g}", f"{(a.lam+1)/1000:g}", f"{a.lam/1000:g}"], L[0]
open(f"{dst}/optics_0.txt", "w").write("\n".join(L))

# roughness: per-mirror sigma (0 = smooth, no scattering), same B, C
SIG = {"PM": a.sigma_pm, "SM": a.sigma_sm, "TM": a.sigma_tm}
for m in ("PM", "SM", "TM"):
    open(f"{dst}/rough_{m}.txt", "w").write(
        "# scattering-only coating file (no reflectance table -> throughput unchanged)\n"
        "# scattering sigma[m, per-mirror total rms] B[m] C\n"
        f"scattering {SIG[m]!r} {a.B!r} {a.C!r}\n")

# perturbation: master (unshifted) + in-plane slide of image surface (surface 4)
P = [l.rstrip("\r\n") for l in open(MASTER_PERT)]
vals = {}
for l in P:
    t = l.split()
    if len(t) > 7 and t[1] == "4" and t[2] == "body":
        vals[int(t[3])] = float(t[7])
sa, sb = a.ab if a.ab else json.load(open(a.shifts))[str(a.field)]
phi, psi, th = vals.get(0, 0.0), vals.get(1, 0.0), vals.get(2, 0.0)
c, s = math.cos, math.sin
R = [[c(psi)*c(phi) - c(th)*s(phi)*s(psi),  c(psi)*s(phi) + c(th)*c(phi)*s(psi), s(psi)*s(th)],
     [-s(psi)*c(phi) - c(th)*s(phi)*c(psi), -s(psi)*s(phi) + c(th)*c(phi)*c(psi), c(psi)*s(th)],
     [s(th)*s(phi), -s(th)*c(phi), c(th)]]
loc = (sa, sb, 0.0)
d = [sum(R[k][i]*loc[k] for k in range(3)) for i in range(3)]
new = {3: vals.get(3, 0.0) + d[0], 4: vals.get(4, 0.0) + d[1], 5: vals.get(5, 0.0) + d[2]}
out, seen = [], set()
for l in P:
    t = l.split()
    if len(t) > 7 and t[1] == "4" and t[2] == "body" and int(t[3]) in new:
        t[7] = f"{new[int(t[3])]:.10f}"; seen.add(int(t[3])); l = " ".join(t)
    out.append(l)
for dof, nm in [(3, "imagex"), (4, "imagey"), (5, "imagez")]:
    if dof not in seen:
        out.append(f"{nm} 4 body {dof} random {20+dof} 0.0 {new[dof]:.10f} 0.0 0.0 0.0 0.0 0.0 0.0 0.0")
open(f"{dst}/perturbation.txt", "w").write("\n".join(out) + "\n")

# single chip at the image-surface origin
hdr = [l for l in open(f"{BASE}/focalplanelayout.txt") if l.startswith("#")]
zern = " ".join(["0.0"] * 21)
open(f"{dst}/focalplanelayout.txt", "w").writelines(hdr + [
    f"chip\t0.0 0.0\t{a.pix} {a.npix} {a.npix} silicon CCD frame 0.1 0.1\tGroup0 0.0 0.0 0.0 0.0 0.0 0.0 zern {zern}\n"])
shdr = [l for l in open(f"{BASE}/segmentation.txt") if l.startswith("#")]
open(f"{dst}/segmentation.txt", "w").writelines(shdr + [
    f"chip\t   1\t     {a.npix}        {a.npix} 0 0 0 0 0 0\n",
    f"chip_amplifier\t0    {a.npix-1}   0    {a.npix-1} 0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0 0 0 0 0 0 0\n"])
json.dump(dict(field=a.field, xy_deg=FIELDS[a.field], a=sa, b=sb, sigma_pm=a.sigma_pm, sigma_sm=a.sigma_sm, sigma_tm=a.sigma_tm, lam_nm=a.lam, B=a.B, C=a.C,
               pix=a.pix, npix=a.npix, radii=a.radii), open(f"{dst}/field9_meta.json", "w"))

# one-star catalog: RA = atan(tanX), Dec = atan(tanY cosX)  (as validated in make_field.py)
X, Y = FIELDS[a.field]
ra = math.degrees(math.atan(math.tan(math.radians(X)))) % 360.0
dec = math.degrees(math.atan(math.tan(math.radians(Y)) * math.cos(math.radians(X))))
open(f"{OUT}/cat/{a.name}", "w").write(
    f"rightascension 0\ndeclination 0\nfilter 0\nvistime {a.vistime:.0f}\nrotskypos 0\nrottelpos 0\n"
    f"object {a.field} {ra:.10f} {dec:.10f} 20 ../sky/sed_mono{a.lam}.txt 0 0 0 0 0 0 point none none\n")
print(f"{dst}: F{a.field} (a,b)=({sa:.5f},{sb:.5f}) sigma PM/SM/TM {a.sigma_pm:g}/{a.sigma_sm:g}/{a.sigma_tm:g} lam {a.lam} pix {a.pix} x {a.npix} radii {a.radii}")
