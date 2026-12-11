#!/usr/bin/env python
"""Summarize a PhoSim run directory (text + PNG previews).

Usage:
    summarize.py RUN_DIR [--exit RC] [--elapsed SECONDS]
    summarize.py --files IMAGE.fits[.gz] ... [--png-dir DIR]   (ad-hoc, prints to stdout)

For every electron image (*_e_*.fits*) it reports shape, min/max/sum,
sigma-clipped background, the brightest source's centroid, FWHM estimates
and 50%/80% encircled-energy radii, and writes a PNG preview
(log-stretched full frame + zoomed cutout + radial/encircled-energy curves).
Only numpy/astropy/matplotlib are required (no scipy).
"""
import argparse
import glob
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.visualization import ImageNormalize, LogStretch, AsinhStretch, ZScaleInterval


def human(n):
    for unit in ["B", "KB", "MB", "GB"]:
        if n < 1024 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024.0


def box_smooth(img, k=5):
    """k x k box filter via cumulative sums (same shape, edges zero-padded)."""
    p = k // 2
    a = np.pad(img, p + 1, mode="constant")
    c = a.cumsum(0).cumsum(1)
    s = c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]
    return s[: img.shape[0], : img.shape[1]] / (k * k)


def analyze(img):
    d = np.asarray(img, dtype=np.float64)
    ny, nx = d.shape
    res = {"shape": (ny, nx), "min": float(d.min()), "max": float(d.max()),
           "sum": float(d.sum()), "nonzero": int((d != 0).sum())}

    mean, med, std = sigma_clipped_stats(d, sigma=3.0, maxiters=5)
    res.update(bkg_median=float(med), bkg_mean=float(mean), bkg_std=float(std))
    s = d - med

    # brightest source: peak of the 5x5 box-smoothed image (robust to single hot pixels)
    sm = box_smooth(s, 5)
    py, px = np.unravel_index(np.argmax(sm), sm.shape)
    res["peak_pix"] = (int(px), int(py))
    res["peak_value"] = float(d[py, px])

    yy, xx = np.indices(d.shape)
    # iterative first-moment centroid in r=10 px aperture
    cx, cy = float(px), float(py)
    for _ in range(10):
        r = np.hypot(xx - cx, yy - cy)
        m = (r <= 10) & (s > 0)
        w = s[m]
        if w.sum() <= 0:
            break
        ncx, ncy = (xx[m] * w).sum() / w.sum(), (yy[m] * w).sum() / w.sum()
        if abs(ncx - cx) < 1e-3 and abs(ncy - cy) < 1e-3:
            cx, cy = ncx, ncy
            break
        cx, cy = ncx, ncy
    res["centroid"] = (float(cx), float(cy))

    # aperture for EE: up to 300 px or the image edge
    rlim = float(min(300.0, cx, cy, nx - 1 - cx, ny - 1 - cy))
    rlim = max(rlim, 3.0)
    r = np.hypot(xx - cx, yy - cy)
    m = r <= rlim
    rv, fv = r[m], s[m]
    order = np.argsort(rv)
    rv, fv = rv[order], fv[order]
    cum = np.cumsum(fv)
    tot = cum[-1]
    res["ee_rlim"] = rlim
    res["ee_total"] = float(tot)
    pos_total = float(s[s > 0].sum())
    res["ee_frac_of_image"] = float(tot / pos_total) if pos_total > 0 else float("nan")

    def ee_radius(frac):
        if tot <= 0:
            return float("nan")
        i = np.searchsorted(cum, frac * tot)
        return float(rv[min(i, len(rv) - 1)])

    res["ee50"] = ee_radius(0.5)
    res["ee80"] = ee_radius(0.8)

    # radial profile (1 px bins)
    nb = int(np.ceil(rlim))
    bins = np.minimum(rv.astype(int), nb - 1)
    prof_sum = np.bincount(bins, weights=fv, minlength=nb)
    prof_n = np.bincount(bins, minlength=nb)
    prof = np.where(prof_n > 0, prof_sum / np.maximum(prof_n, 1), np.nan)
    res["profile"] = prof
    res["growth"] = (rv, cum / tot if tot > 0 else cum)

    # FWHM (a): half-max of the azimuthal profile, sub-pixel interpolation
    rc = np.arange(nb) + 0.5
    pk = np.nanmax(prof[:3]) if nb >= 3 else np.nanmax(prof)
    fwhm_prof = float("nan")
    if pk > 0:
        below = np.where(prof < pk / 2)[0]
        if len(below):
            i = below[0]
            if i == 0:
                fwhm_prof = 2 * rc[0]
            else:
                r0, r1, p0, p1 = rc[i - 1], rc[i], prof[i - 1], prof[i]
                rh = r0 + (pk / 2 - p0) * (r1 - r0) / (p1 - p0) if p1 != p0 else r0
                fwhm_prof = 2 * float(rh)
    res["fwhm_profile"] = fwhm_prof

    # FWHM (b): second moments within r <= max(3*EE50, 5) px, Gaussian-equivalent
    ra = max(3 * res["ee50"], 5.0) if np.isfinite(res["ee50"]) else 10.0
    m2 = (r <= ra) & (s > 0)
    w = s[m2]
    if w.sum() > 0:
        dx, dy = xx[m2] - cx, yy[m2] - cy
        ixx, iyy, ixy = (w * dx * dx).sum() / w.sum(), (w * dy * dy).sum() / w.sum(), (w * dx * dy).sum() / w.sum()
        sig = np.sqrt(max((ixx + iyy) / 2, 0))
        res["fwhm_moments"] = float(2.3548 * sig)
        # ellipticity from moments
        t = np.sqrt(((ixx - iyy) / 2) ** 2 + ixy ** 2)
        a2, b2 = (ixx + iyy) / 2 + t, (ixx + iyy) / 2 - t
        res["ellipticity"] = float(1 - np.sqrt(max(b2, 0) / a2)) if a2 > 0 else float("nan")
        res["moment_radius"] = ra
    else:
        res["fwhm_moments"] = res["ellipticity"] = float("nan")
        res["moment_radius"] = ra
    return res


def make_png(img, res, title, path):
    d = np.asarray(img, dtype=np.float64)
    cx, cy = res["centroid"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))

    # 1) full frame, log stretch (zscale if there is a real background)
    ax = axes[0]
    if res["bkg_std"] > 0:
        vmin, vmax = ZScaleInterval().get_limits(d)
        vmax = max(vmax, np.percentile(d, 99.9))
        norm = ImageNormalize(vmin=vmin, vmax=vmax, stretch=AsinhStretch(0.05))
        lab = "asinh (zscale floor)"
    else:
        norm = ImageNormalize(vmin=0, vmax=max(d.max(), 1), stretch=LogStretch(1000))
        lab = "log"
    im = ax.imshow(d, origin="lower", cmap="magma", norm=norm, interpolation="nearest")
    ax.set_title(f"full frame {d.shape[1]}x{d.shape[0]} ({lab})", fontsize=10)
    ax.plot(cx, cy, "+", color="cyan", ms=14, mew=1.2)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)

    # 2) zoomed cutout around the brightest source
    ax = axes[1]
    ee80 = res["ee80"] if np.isfinite(res["ee80"]) else 10
    hw = int(np.clip(np.ceil(2.5 * ee80), 16, 256))
    x0, x1 = int(max(cx - hw, 0)), int(min(cx + hw + 1, d.shape[1]))
    y0, y1 = int(max(cy - hw, 0)), int(min(cy + hw + 1, d.shape[0]))
    cut = d[y0:y1, x0:x1]
    norm2 = ImageNormalize(vmin=max(res["bkg_median"], 0), vmax=max(cut.max(), 1), stretch=LogStretch(1000))
    im2 = ax.imshow(cut, origin="lower", cmap="magma", norm=norm2, interpolation="nearest",
                    extent=(x0 - 0.5, x1 - 0.5, y0 - 0.5, y1 - 0.5))
    for rad, col, name in [(res["ee50"], "cyan", "EE50"), (res["ee80"], "lime", "EE80")]:
        if np.isfinite(rad):
            ax.add_patch(plt.Circle((cx, cy), rad, fill=False, color=col, lw=1.2, label=f"{name} r={rad:.1f}px"))
    ax.plot(cx, cy, "+", color="white", ms=10)
    ax.legend(loc="upper right", fontsize=8, framealpha=0.5)
    ax.set_title(f"cutout ±{hw}px @ ({cx:.1f}, {cy:.1f}) (log)", fontsize=10)
    fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.02)

    # 3) radial profile + growth curve
    ax = axes[2]
    prof = res["profile"]
    rc = np.arange(len(prof)) + 0.5
    rmax_plot = min(len(prof), max(4 * ee80, 20))
    sel = rc <= rmax_plot
    pk = np.nanmax(prof[:3]) if np.nanmax(prof[:3]) > 0 else 1
    ax.plot(rc[sel], prof[sel] / pk, "o-", ms=3, color="tab:orange", label="radial profile (norm.)")
    rv, g = res["growth"]
    gs = rv <= rmax_plot
    ax.plot(rv[gs], g[gs], "-", color="tab:blue", label="encircled energy")
    ax.axhline(0.5, color="gray", ls=":", lw=0.8); ax.axhline(0.8, color="gray", ls=":", lw=0.8)
    for rad, col in [(res["ee50"], "cyan"), (res["ee80"], "lime")]:
        if np.isfinite(rad):
            ax.axvline(rad, color=col, lw=1)
    if np.isfinite(res["fwhm_profile"]):
        ax.axvline(res["fwhm_profile"] / 2, color="tab:orange", ls="--", lw=1, label=f"HWHM {res['fwhm_profile']/2:.2f}px")
    ax.set_xlabel("radius [px]"); ax.set_ylim(-0.02, 1.05); ax.set_xlim(0, rmax_plot)
    ax.legend(fontsize=8, loc="center right"); ax.grid(alpha=0.3)
    ax.set_title("profile / encircled energy", fontsize=10)

    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def format_result(name, res, hdr):
    cx, cy = res["centroid"]
    L = [f"[{name}]",
         f"  shape            : {res['shape'][1]} x {res['shape'][0]} (nx x ny)",
         f"  min / max / sum  : {res['min']:.6g} / {res['max']:.6g} / {res['sum']:.6g}",
         f"  nonzero pixels   : {res['nonzero']}",
         f"  background       : median {res['bkg_median']:.4g}, clipped mean {res['bkg_mean']:.4g}, std {res['bkg_std']:.4g}",
         f"  brightest source : peak pixel (x,y)=({res['peak_pix'][0]}, {res['peak_pix'][1]}) value {res['peak_value']:.6g}",
         f"  centroid (0-based x,y): ({cx:.2f}, {cy:.2f})   [ds9/FITS 1-based: ({cx+1:.2f}, {cy+1:.2f})]",
         f"  FWHM             : {res['fwhm_profile']:.2f} px (radial-profile half max), "
         f"{res['fwhm_moments']:.2f} px (2nd moments, r<={res['moment_radius']:.1f}px, Gaussian-equiv.)",
         f"  ellipticity      : {res['ellipticity']:.3f} (from 2nd moments)",
         f"  encircled energy : EE50 r = {res['ee50']:.2f} px, EE80 r = {res['ee80']:.2f} px "
         f"(total within r={res['ee_rlim']:.0f}px = {res['ee_total']:.6g}, "
         f"{100*res['ee_frac_of_image']:.1f}% of all positive flux in image)"]
    keys = [k for k in ("EXPTIME", "PIXSIZE", "FILTER", "OBSID", "SEED") if k in hdr]
    if keys:
        L.append("  header           : " + ", ".join(f"{k}={hdr[k]}" for k in keys))
    return "\n".join(L)


def process_images(paths, png_dir):
    blocks, pngs = [], []
    for p in paths:
        name = os.path.basename(p)
        try:
            with fits.open(p, memmap=False) as h:
                hdu = next((x for x in h if x.data is not None and x.data.ndim == 2), None)
                if hdu is None:
                    blocks.append(f"[{name}]\n  no 2-D image data"); continue
                img, hdr = hdu.data, hdu.header
                res = analyze(img)
                blocks.append(format_result(name, res, hdr))
                if png_dir:
                    stem = name.replace(".fits.gz", "").replace(".fits", "")
                    out = os.path.join(png_dir, stem + ".png")
                    make_png(img, res, name, out)
                    pngs.append(out)
        except Exception as e:  # keep going for other images
            blocks.append(f"[{name}]\n  ERROR: {type(e).__name__}: {e}")
    return blocks, pngs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?")
    ap.add_argument("--exit", dest="rc", default=None)
    ap.add_argument("--elapsed", type=float, default=None)
    ap.add_argument("--files", nargs="+")
    ap.add_argument("--png-dir")
    a = ap.parse_args()

    if a.files:
        if a.png_dir:
            os.makedirs(a.png_dir, exist_ok=True)
        blocks, pngs = process_images(a.files, a.png_dir)
        print("\n\n".join(blocks))
        for p in pngs:
            print("png:", p)
        return

    run = os.path.abspath(a.run_dir)
    out_dir, png_dir = os.path.join(run, "output"), os.path.join(run, "png")
    os.makedirs(png_dir, exist_ok=True)
    rc, el = a.rc, a.elapsed
    if (rc is None or el is None) and os.path.exists(os.path.join(run, "exit_status")):
        r0, e0 = open(os.path.join(run, "exit_status")).read().split()[:2]
        rc = rc if rc is not None else r0
        el = el if el is not None else float(e0)

    L = [f"PhoSim run summary: {run}"]
    cmdf = os.path.join(run, "cmd.txt")
    if os.path.exists(cmdf):
        lines = open(cmdf).read().strip().splitlines()
        L.append("command: " + lines[-1])
        ev = [l.split(":", 1)[1].strip() for l in lines if l.startswith("# events:")]
        L.append("event file: " + (ev[0] if ev else "unknown (not recorded)"))
    L.append(f"exit status: {rc}" + ("  (OK)" if str(rc) == "0" else "  (FAILED)" if rc is not None else ""))
    if el is not None:
        L.append(f"elapsed: {el:.0f} s ({int(el)//60}m{int(el)%60:02d}s)")

    files = sorted(glob.glob(os.path.join(out_dir, "*")))
    L.append(f"\noutput files ({len(files)}) in {out_dir}:")
    for f in files:
        L.append(f"  {human(os.path.getsize(f)):>10}  {os.path.basename(f)}")
    if not files:
        L.append("  (none) — check run.log")

    eimgs = [f for f in files if "_e_" in os.path.basename(f) and ".fits" in f]
    blocks, pngs = process_images(eimgs, png_dir)
    if blocks:
        L.append("\nelectron images:")
        L.append("\n\n".join(blocks))
    if pngs:
        L.append("\npreviews:")
        L += [f"  {p}" for p in pngs]

    text = "\n".join(L) + "\n"
    with open(os.path.join(run, "summary.txt"), "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
