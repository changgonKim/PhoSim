#!/usr/bin/env python3
"""NGC 5907 PhoSim inputs (MESSIER option-D setup). New copies only.
  instruments: inst/ngc_<case>/  copied from pipeline/field9/inst/F5_s1p16 (option D: pupil1 300 mm, PM/SM/TM
               260.2490818684/92.3969836618/188.8203544688, Det 100, structure.txt pupilscreen + pupilscreen.fits,
               480 nm band, F5 image-surface slide), with rough_PM/SM/TM.txt set to the case sigma (B 1 mm, C 1.3) and
               one chip of 2094 x 1571 pixels of 20 um (2.0 x 1.5 deg at 0.17189"/um; x = long field axis).
               case: smooth (sigma 0 on all mirrors = no roughness scattering), s0p1, s0p5, s1p0, s2p0
               (sigma_band 0.1/0.5/1/2 nm -> sigma_tot 0.116/0.58/1.16/2.32 nm).
  catalog:     cat/ngc5907_<nphot>[_seed<k>]: pointing RA 228.9740 Dec +56.3288, rotskypos 0; disk + stream FITS image
               sources (PHOSIM_IMAGE_DIR = scene/) and the Gaia stars, all with ../sky/sed_mono480.txt; vistime set so
               that the total number of launched photons is <nphot> (calibration: g = 20 at vistime 1375000 -> 9.99e7).
Usage: make_ngc.py inst            -> the 5 instrument folders
       make_ngc.py cat NPHOT [SEED] -> one catalog (prints its path)"""
import json, math, os, shutil, sys
H = os.path.dirname(os.path.abspath(__file__))
SRC = "/home/irlab/Desktop/changgon/phosim/pipeline/field9/inst/F5_s1p16"
CASES = {"smooth": (0.0, None), "s0p1": (1.16e-10, 0.1), "s0p5": (5.8e-10, 0.5), "s1p0": (1.16e-9, 1.0), "s2p0": (2.32e-9, 2.0)}
NX, NY, PIX = 2094, 1571, 20.0
RA0, DEC0 = 228.9740, 56.3288

def inst():
    for c, (s, band) in CASES.items():
        d = f"{H}/inst/ngc_{c}"
        if os.path.exists(d): shutil.rmtree(d)        # only our own pipeline/ngc5907_phosim/inst/<name>
        shutil.copytree(SRC, d); os.remove(f"{d}/field9_meta.json")
        for m in ("PM", "SM", "TM"):
            open(f"{d}/rough_{m}.txt", "w").write(
                "# scattering-only coating file (no reflectance table -> throughput unchanged)\n"
                "# scattering sigma[m, per-mirror total rms] B[m] C\n" f"scattering {s!r} 0.001 1.3\n")
        hdr = [l for l in open(f"{SRC}/focalplanelayout.txt") if l.startswith("#")]
        zern = " ".join(["0.0"] * 21)
        open(f"{d}/focalplanelayout.txt", "w").writelines(hdr + [
            f"chip\t0.0 0.0\t{PIX} {NX} {NY} silicon CCD frame 0.1 0.1\tGroup0 0.0 0.0 0.0 0.0 0.0 0.0 zern {zern}\n"])
        shdr = [l for l in open(f"{SRC}/segmentation.txt") if l.startswith("#")]
        open(f"{d}/segmentation.txt", "w").writelines(shdr + [
            f"chip\t   1\t     {NX}        {NY} 0 0 0 0 0 0\n",
            f"chip_amplifier\t0    {NX-1}   0    {NY-1} 0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0 0 0 0 0 0 0\n"])
        json.dump(dict(case=c, sigma_tot_m=s, sigma_band_nm=band, B=0.001, C=1.3, nx=NX, ny=NY, pix_um=PIX, source=SRC),
                  open(f"{d}/ngc_meta.json", "w"))
        print(d)

def cat(nphot, seed=None):
    info = json.load(open(f"{H}/scene/scene_info.json"))
    lines, fl = [], []
    # disk: image centred on the galaxy (pixel nx/2, ny/2 = CRPIX-1 = galaxy centre), 1"/pix, rotation 0 (N up, E left)
    lines.append(f"object 1 {RA0:.8f} {DEC0:.8f} {info['disk']['g_total']:.4f} ../sky/sed_mono480.txt 0 0 0 0 0 0 "
                 f"disk_ngc5907_1arcsec.fits 1.0 0 none none"); fl.append(info["disk"]["g_total"])
    s = info["stream"]
    lines.append(f"object 2 {s['center_radec'][0]:.8f} {s['center_radec'][1]:.8f} {s['g_total']:.4f} ../sky/sed_mono480.txt "
                 f"0 0 0 0 0 0 stream_ngc5907_dragonfly.fits {s['pix_arcsec']:.6f} 0 none none"); fl.append(s["g_total"])
    for l in open(f"{H}/scene/stars_gaia_dr3.csv"):
        if l.startswith("#") or l.startswith("source_id"): continue
        sid, ra, dec, G, x, g = l.strip().split(",")
        lines.append(f"object {sid} {float(ra):.8f} {float(dec):.8f} {float(g):.4f} ../sky/sed_mono480.txt 0 0 0 0 0 0 point none none")
        fl.append(float(g))
    mtot = -2.5 * math.log10(sum(10 ** (-0.4 * m) for m in fl))
    vt = 1375000 * (nphot / 9.99e7) * 10 ** (0.4 * (mtot - 20))
    os.makedirs(f"{H}/cat", exist_ok=True)
    p = f"{H}/cat/ngc5907_{nphot:.0e}" + (f"_seed{seed}" if seed else "")
    with open(p, "w") as fh:
        if seed: fh.write(f"seed {seed}\n")
        fh.write(f"rightascension {RA0}\ndeclination {DEC0}\nfilter 0\nvistime {vt:.6f}\nrotskypos 0\nrottelpos 0\n")
        fh.write("\n".join(lines) + "\n")
    print(p, f"total g {mtot:.4f}, vistime {vt:.6f}, objects {len(lines)}")

if __name__ == "__main__":
    if sys.argv[1] == "inst": inst()
    else: cat(float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else None)
