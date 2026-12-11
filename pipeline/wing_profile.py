#!/usr/bin/env python
"""Azimuthally averaged PSF wing profiles: baseline vs. rough-mirror PhoSim runs.

Usage:
  wing_profile.py --base BASE_e.fits.gz --rough ROUGH_e.fits.gz [--pix 2.0] [--efl 1200]
                  [--rsplit 10] [--nbins 40] [--rmin 0.5] [--rmax 340] [--png OUT.png]
                  [--sigma 1e-9] [--lam 600e-9] [--B 0.046] [--C 3.1] [--theta PM SM TM (deg)]

Profile: mean pixel value in each log-spaced annulus divided by the image total
(surface brightness per pixel, normalised to total flux), vs radius in arcsec
(1 arcsec = efl[mm]*1e3*pi/648000 um).  Centre = flux-weighted centroid within
30 px of the peak.  Scattered fraction = (F_rough(r>rsplit) - F_base(r>rsplit)),
each as a fraction of its own image total.
Analytic: per-mirror TIS 1-exp(-(4 pi sigma cos(theta_i)/lambda)^2), summed;
expected fraction beyond rsplit from the K-correlation profile PhoSim samples,
p(u) ~ u/(1+u^2)^((C+1)/2), u = theta*B/lambda in [0, 40) (photonmanipulate.cpp:81,
telescopesetup.cpp:1048-1062).
"""
import argparse, json, math
import numpy as np
from astropy.io import fits

ap = argparse.ArgumentParser()
ap.add_argument("--base", required=True); ap.add_argument("--rough", required=True)
ap.add_argument("--pix", type=float, default=2.0); ap.add_argument("--efl", type=float, default=1200.0)
ap.add_argument("--rsplit", type=float, default=10.0); ap.add_argument("--nbins", type=int, default=40)
ap.add_argument("--rmin", type=float, default=0.5); ap.add_argument("--rmax", type=float, default=340.0)
ap.add_argument("--png"); ap.add_argument("--json")
ap.add_argument("--sigma", type=float, default=1e-9); ap.add_argument("--lam", type=float, default=600e-9)
ap.add_argument("--B", type=float, default=0.046); ap.add_argument("--C", type=float, default=3.1)
ap.add_argument("--theta", type=float, nargs="+", default=[0.0, 0.0, 0.0])
a = ap.parse_args()

um_per_as = a.efl * 1e3 * math.pi / 648000.0
as_per_px = a.pix / um_per_as
edges = np.logspace(math.log10(a.rmin), math.log10(a.rmax), a.nbins + 1)
rc = np.sqrt(edges[:-1] * edges[1:])


def load(path):
    d = fits.getdata(path).astype(float)
    py, px = np.unravel_index(np.argmax(d), d.shape)
    yy, xx = np.indices(d.shape)
    m = (xx - px) ** 2 + (yy - py) ** 2 <= 30 ** 2
    cx = (d * xx)[m].sum() / d[m].sum(); cy = (d * yy)[m].sum() / d[m].sum()
    r = np.hypot(xx - cx, yy - cy) * as_per_px
    tot = d.sum()
    idx = np.digitize(r.ravel(), edges) - 1
    ok = (idx >= 0) & (idx < a.nbins)
    s = np.bincount(idx[ok], weights=d.ravel()[ok], minlength=a.nbins)
    n = np.bincount(idx[ok], minlength=a.nbins)
    prof = np.where(n > 0, s / np.maximum(n, 1) / tot, np.nan)
    out = d[r > a.rsplit].sum() / tot
    edge = min(cx, cy, d.shape[1] - 1 - cx, d.shape[0] - 1 - cy) * as_per_px
    return dict(img=d, cx=cx, cy=cy, total=tot, prof=prof, npix=n, frac_out=out, edge_as=edge,
                frac_out_err=math.sqrt(max(d[r > a.rsplit].sum(), 1)) / tot)


B = load(a.base); R = load(a.rough)
ratio = R["prof"] / B["prof"]
scat = R["frac_out"] - B["frac_out"]
scat_err = math.hypot(R["frac_out_err"], B["frac_out_err"])

tis = [1 - math.exp(-(4 * math.pi * a.sigma * math.cos(math.radians(t)) / a.lam) ** 2) for t in a.theta]
TIS = sum(tis)
u = np.linspace(0, 40, 400001)[1:]
p = u / (1 + u ** 2) ** ((a.C + 1) / 2)
usplit = (a.rsplit / 206264.806) * a.B / a.lam
f_beyond = p[u > usplit].sum() / p.sum()
expected = TIS * f_beyond

res = dict(arcsec_per_px=as_per_px, um_per_arcsec=um_per_as,
           base=dict(total=B["total"], cx=B["cx"], cy=B["cy"], frac_out=B["frac_out"], edge_arcsec=B["edge_as"]),
           rough=dict(total=R["total"], cx=R["cx"], cy=R["cy"], frac_out=R["frac_out"], edge_arcsec=R["edge_as"]),
           scattered_fraction=scat, scattered_fraction_err=scat_err,
           TIS_per_mirror=tis, TIS_sum=TIS, theta_deg=a.theta, u_split=usplit,
           kcorr_fraction_beyond_split=f_beyond, expected_scattered_beyond_split=expected,
           max_scatter_angle_arcsec=40 * a.lam / a.B * 206264.806,
           r_arcsec=rc.round(4).tolist(), I_base=B["prof"].tolist(), I_rough=R["prof"].tolist(), ratio=ratio.tolist())
if a.json:
    json.dump(res, open(a.json, "w"), indent=1)

print(f"plate scale: {um_per_as:.4f} um/arcsec, {as_per_px:.4f} arcsec/px; usable radius {min(B['edge_as'], R['edge_as']):.1f} arcsec")
print(f"base : total {B['total']:.6g}, centre ({B['cx']:.2f},{B['cy']:.2f}) px, fraction outside {a.rsplit:g}\" = {B['frac_out']:.4e}")
print(f"rough: total {R['total']:.6g}, centre ({R['cx']:.2f},{R['cy']:.2f}) px, fraction outside {a.rsplit:g}\" = {R['frac_out']:.4e}")
print(f"scattered fraction (rough - base, r>{a.rsplit:g}\"): {scat:.4e} +/- {scat_err:.1e} (Poisson)")
print(f"analytic TIS per mirror (theta_i = {', '.join(f'{t:.2f}' for t in a.theta)} deg): {', '.join(f'{t:.4e}' for t in tis)}; sum {TIS:.4e}")
print(f"K-correlation (B={a.B} m, C={a.C}): u at {a.rsplit:g}\" = {usplit:.3f}; fraction of scattered light beyond = {f_beyond:.4f}; "
      f"expected scattered beyond {a.rsplit:g}\" = {expected:.4e}; max scatter angle 40*lam/B = {res['max_scatter_angle_arcsec']:.1f}\"")
fmt = lambda v: "[" + ", ".join("nan" if not np.isfinite(x) else f"{x:.4e}" for x in v) + "]"
print("PROFILE base r_arcsec:" + "[" + ", ".join(f"{x:.4g}" for x in rc) + "] I:" + fmt(B["prof"]))
print("PROFILE rough r_arcsec:" + "[" + ", ".join(f"{x:.4g}" for x in rc) + "] I:" + fmt(R["prof"]))
print("PROFILE ratio r_arcsec:" + "[" + ", ".join(f"{x:.4g}" for x in rc) + "] I:" + fmt(ratio))

if a.png:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.4]))
    ax1.loglog(rc, B["prof"], "o-", ms=3, label="baseline sigma=0")
    ax1.loglog(rc, R["prof"], "s-", ms=3, label=f"sigma={a.sigma*1e9:g} nm, B={a.B} m, C={a.C}")
    ax1.axvline(a.rsplit, color="gray", ls=":", lw=1); ax1.axvline(res["max_scatter_angle_arcsec"], color="gray", ls="--", lw=1)
    ax1.set_ylabel("surface brightness per pixel / total flux"); ax1.legend(); ax1.grid(alpha=0.3, which="both")
    ax1.set_title(f"F5 600 nm wing profiles (PhoSim v6.3.1); scattered frac r>{a.rsplit:g}\": {scat:.2e} (analytic {expected:.2e})", fontsize=9)
    ax2.semilogx(rc, ratio, "k.-"); ax2.axhline(1, color="gray", lw=0.8)
    ax2.set_ylabel("rough / base"); ax2.set_xlabel("radius [arcsec]  (1\" = %.3f um)" % um_per_as); ax2.grid(alpha=0.3, which="both")
    ax2.set_yscale("log")
    fig.tight_layout(); fig.savefig(a.png, dpi=100); plt.close(fig)
    print("png:", a.png)
