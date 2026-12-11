#!/usr/bin/env python
"""Create a per-field PhoSim instrument dir + one-star catalog for the 9-field Zemax comparison.

The chip stays at (0,0); instead the image surface (perturbation surface 4, 'image*')
is slid within its own (tilted) plane by an in-plane offset (a, b) [mm, image-surface
local frame], plus an optional defocus along the surface normal (c) [mm]:
    lab shift d = R^T (a, b, c),  R = PhoSim euler rotation of the image surface
(telescopesetup.cpp:548-560; local = R (lab - d)).  The shift is added to the
image surface's lab-frame decenter x/y (body dof 3/4) and z (body dof 5, 'defocus').

Usage:
  make_field.py --field N --a MM --b MM [--c MM] [--src INSTDIR] [--name SUFFIX]
                [--pix UM --npix N] [--platescale UM_PER_DEG] [--radii PM SM TM Det]
Writes data/<src>_<name>/ and examples/star_CK_9field_F<N>.
Never modifies the source instrument dir.
"""
import argparse, math, os, shutil

PHOSIM = "/home/irlab/Desktop/changgon/phosim/phosim-github/phosim_release"
FIELDS = {1: (-2.25, .75), 2: (0, .75), 3: (2.25, .75), 4: (-2.25, 0), 5: (0, 0),
          6: (2.25, 0), 7: (-2.25, -.75), 8: (0, -.75), 9: (2.25, -.75)}

ap = argparse.ArgumentParser()
ap.add_argument("--field", type=int, required=True)
ap.add_argument("--a", type=float, default=0.0)
ap.add_argument("--b", type=float, default=0.0)
ap.add_argument("--c", type=float, default=0.0)
ap.add_argument("--src", default="CK_messier_XYpol_3mirror_v0.5_6thorder")
ap.add_argument("--name", required=True)
ap.add_argument("--pix", type=float, default=0.193671875)
ap.add_argument("--npix", type=int, default=1024)
ap.add_argument("--platescale", type=float, default=10.0)
ap.add_argument("--radii", type=float, nargs=4)
ap.add_argument("--det", type=float, help="override Det outer radius only (mm)")
ap.add_argument("--wave", type=float, nargs=3, default=[0.599, 0.601, 0.600],
                help="optics line wavelength band: min max centre (um)")
a = ap.parse_args()

src = os.path.join(PHOSIM, "data", a.src)
dst = os.path.join(PHOSIM, "data", f"{a.src}_{a.name}")
if os.path.exists(dst):
    shutil.rmtree(dst) if os.path.basename(dst).startswith(a.src + "_9field_") else exit(f"refusing to replace {dst}")
shutil.copytree(src, dst)

# optics: plate scale (+ optional outer radii)
lines = open(f"{dst}/optics_0.txt").read().split("\n")
t = lines[0].split()
t[2], t[3], t[4] = (f"{w}" for w in a.wave)
t[5] = f"{a.platescale}"; lines[0] = " ".join(t)
radii = dict(zip(["PM", "SM", "TM", "Det"], a.radii)) if a.radii else {}
if a.det is not None:
    radii["Det"] = a.det
for name, rad in radii.items():
    for j, l in enumerate(lines):
        tok = l.split()
        if tok and tok[0] == name:
            tok[4] = f"{rad}"; lines[j] = "\t".join(tok)
open(f"{dst}/optics_0.txt", "w").write("\n".join(lines))

# perturbation: read image euler angles and decenters, add R^T (a,b,c)
P = [l.rstrip("\n") for l in open(f"{dst}/perturbation.txt")]
vals = {}
for l in P:
    tok = l.split()
    if tok and tok[1] == "4" and tok[2] == "body":
        vals[int(tok[3])] = float(tok[7])
phi, psi, th = vals.get(0, 0.0), vals.get(1, 0.0), vals.get(2, 0.0)
c, s = math.cos, math.sin
R = [[c(psi)*c(phi) - c(th)*s(phi)*s(psi),  c(psi)*s(phi) + c(th)*c(phi)*s(psi), s(psi)*s(th)],
     [-s(psi)*c(phi) - c(th)*s(phi)*c(psi), -s(psi)*s(phi) + c(th)*c(phi)*c(psi), c(psi)*s(th)],
     [s(th)*s(phi), -s(th)*c(phi), c(th)]]
loc = (a.a, a.b, a.c)
d = [sum(R[k][i]*loc[k] for k in range(3)) for i in range(3)]   # R^T * loc
new = {3: vals.get(3, 0.0) + d[0], 4: vals.get(4, 0.0) + d[1], 5: vals.get(5, 0.0) + d[2]}
out, seen = [], set()
for l in P:
    tok = l.split()
    if tok and tok[1] == "4" and tok[2] == "body" and int(tok[3]) in new:
        tok[7] = f"{new[int(tok[3])]:.10f}"; seen.add(int(tok[3])); l = " ".join(tok)
    out.append(l)
for dof, nm in [(3, "imagex"), (4, "imagey"), (5, "imagez")]:
    if dof not in seen:
        out.append(f"{nm} 4 body {dof} random {20+dof} 0.0 {new[dof]:.10f} 0.0 0.0 0.0 0.0 0.0 0.0 0.0")
open(f"{dst}/perturbation.txt", "w").write("\n".join(out) + "\n")

# single chip at (0,0)
hdr = [l for l in open(f"{src}/focalplanelayout.txt") if l.startswith("#")]
zern = " ".join(["0.0"] * 21)
open(f"{dst}/focalplanelayout.txt", "w").writelines(hdr + [
    f"chip\t0.0 0.0\t{a.pix} {a.npix} {a.npix} silicon CCD frame 0.1 0.1\tGroup0 0.0 0.0 0.0 0.0 0.0 0.0 zern {zern}\n"])
shdr = [l for l in open(f"{src}/segmentation.txt") if l.startswith("#")]
open(f"{dst}/segmentation.txt", "w").writelines(shdr + [
    f"chip\t   1\t     {a.npix}        {a.npix} 0 0 0 0 0 0\n",
    f"chip_amplifier\t0    {a.npix-1}   0    {a.npix-1} 0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0 0 0 0 0 0 0\n"])

# one-star catalog, Zemax field -> RA = atan(tanX), Dec = +atan(tanY cosX)
X, Y = FIELDS[a.field]
ra = math.degrees(math.atan(math.tan(math.radians(X)))) % 360.0
dec = math.degrees(math.atan(math.tan(math.radians(Y)) * math.cos(math.radians(X))))  # Dec+ = Zemax Y+ (verified, unclipped)
cat = os.path.join(PHOSIM, "examples", f"star_CK_9field_F{a.field}")
open(cat, "w").write(
    "rightascension 0\ndeclination 0\nfilter 0\nvistime 10000000\nrotskypos 0\nrottelpos 0\n"
    f"object {a.field} {ra:.10f} {dec:.10f} 20 ../sky/sed_flat.txt 0 0 0 0 0 0 point none none\n")
print(f"{dst}\n  in-plane (a,b,c)=({a.a:.5f},{a.b:.5f},{a.c:.5f}) mm -> lab shift ({d[0]:+.5f},{d[1]:+.5f},{d[2]:+.5f}) mm"
      f"\n  image decenter x,y,z now {new[3]:.5f} {new[4]:.5f} {new[5]:.5f}\n  catalog {cat}: RA {ra:.10f} Dec {dec:+.10f}")
