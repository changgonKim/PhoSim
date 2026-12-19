#!/usr/bin/env python3
"""NGC 5907 scene for PhoSim v6.3.1 (MESSIER option-D runs). Writes scene/:
  disk_ngc5907_1arcsec.fits   edge-on exponential disk (paper model), 1"/pix, TAN WCS north up / east left
  stream_ngc5907_dragonfly.fits  Dragonfly MRF-filtered g image (van Dokkum et al. 2019), background-subtracted,
                              significant extended emission only, galaxy region removed, 2.5"/pix, original WCS
  stars_gaia_dr3.csv          Gaia DR3 G<21 inside the chip footprint (+ g magnitude)
  scene_info.json             magnitudes, centres, processing parameters
Disk: I(R,z) = I00 (R/hr) K1(R/hr) 2^(-2/ns) sech^(2/ns)(ns z/z0); hr=90", z0=15", ns=2, |R| <= 5 hr, PA 155 deg,
      total g = 10.51 (normalised over the truncated model). R = major-axis coordinate, z = minor-axis coordinate.
Stream: counts -> g with ZP 26.83 (mag = -2.5 log10(counts) + 26.83).
Stars: g = G - (G - g), G - g = 0.13518 - 0.46245 x - 0.25171 x^2 + 0.021349 x^3, x = BP-RP clipped to
      [-0.5, 2.75] (Riello et al. 2021, A&A 649, A3, Table C.2, Gaia EDR3 -> SDSS g); stars without BP-RP get the
      median x of the sample.
Usage: build_scene.py [--chip-wcs WCS_JSON]   (chip footprint from a fitted WCS; default: 2.0 x 1.5 deg box with the
      long side along RA, as expected for rotskypos 0; refined after the orientation test)."""
import argparse, csv, json, os
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.convolution import Gaussian2DKernel, convolve
from astropy.stats import sigma_clipped_stats
from scipy.special import k1
from photutils.background import Background2D, MedianBackground
from photutils.segmentation import detect_sources, detect_threshold

H = os.path.dirname(os.path.abspath(__file__)); OUT = f"{H}/scene"; os.makedirs(OUT, exist_ok=True)
ap = argparse.ArgumentParser(); ap.add_argument("--chip-wcs"); a = ap.parse_args()
RA0, DEC0 = 228.9740, 56.3288
HR, Z0, NS, PA, GTOT, ZP = 90.0, 15.0, 2.0, 155.0, 10.51, 26.83
info = dict(center=[RA0, DEC0], disk=dict(hr=HR, z0=Z0, ns=NS, trunc_hr=5, pa=PA, g_total=GTOT))

def tanwcs(nx, ny, scale_arcsec):
    w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = [RA0, DEC0]
    w.wcs.crpix = [nx / 2 + 1, ny / 2 + 1]          # PhoSim puts image pixel (nx/2, ny/2) (0-based) at the object position
    w.wcs.cd = np.array([[-scale_arcsec / 3600, 0], [0, scale_arcsec / 3600]]); return w

def disk_on(w, shape):
    yy, xx = np.indices(shape); ra, dec = w.pixel_to_world_values(xx, yy)
    xi = (ra - RA0) * np.cos(np.radians(DEC0)) * 3600; eta = (dec - DEC0) * 3600      # east, north [arcsec]
    p = np.radians(PA); R = xi * np.sin(p) + eta * np.cos(p); z = xi * np.cos(p) - eta * np.sin(p)
    x = np.abs(R) / HR
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(x > 0, x * k1(np.maximum(x, 1e-300)), 1.0)
    I = f * 2 ** (-2 / NS) * (1 / np.cosh(NS * z / Z0)) ** (2 / NS)
    I[np.abs(R) > 5 * HR] = 0; return I

# ---- disk image, 1"/pix, 1000 x 1000 (covers |R| <= 450" at any PA, |z| up to ~500")
nd = 1000; wd = tanwcs(nd, nd, 1.0); D = disk_on(wd, (nd, nd)).astype(np.float64)
D /= D.sum()                                   # unit total; magnitude given in the catalog
h = wd.to_header(); h["BUNIT"] = ("relative", "flux fraction per pixel (sum = 1)"); h["GMAG"] = (GTOT, "total g of the disk")
h["COMMENT"] = "NGC 5907 edge-on exponential disk: hr 90\", z0 15\", ns 2, |R|<=5hr, PA 155"
fits.PrimaryHDU(D.astype(np.float32), header=h).writeto(f"{OUT}/disk_ngc5907_1arcsec.fits", overwrite=True)
mu0 = GTOT + 2.5 * np.log10(1.0 / D.max())     # brightest pixel, 1 arcsec^2
info["disk"]["mu_peak_pixel_mag_arcsec2"] = float(mu0)

# ---- stream image
src = f"{H}/download/NGC_5907_SloanG_sub.fits.gz"
S0 = fits.getdata(src).astype(np.float64); hs = fits.getheader(src); ws = WCS(hs)
pix = abs(hs["CD1_1"]) * 3600; nodata = S0 == 0
m0 = detect_threshold(S0, nsigma=2.0, mask=nodata)          # threshold map incl. a background estimate
seg0 = detect_sources(S0, m0, npixels=25, mask=nodata)      # sources, masked in the background fit
srcmask = seg0.data > 0 if seg0 is not None else np.zeros_like(S0, bool)
bkg = Background2D(S0, (64, 64), filter_size=(3, 3), mask=srcmask | nodata, bkg_estimator=MedianBackground())
S1 = np.where(nodata, 0, S0 - bkg.background)
_, _, sig = sigma_clipped_stats(S1[~nodata & ~srcmask], sigma=3)
Sm = convolve(S1, Gaussian2DKernel(1.5), mask=nodata, boundary="extend")
_, _, sigm = sigma_clipped_stats(Sm[~nodata & ~srcmask], sigma=3)
seg = detect_sources(Sm, 2.0 * sigm, npixels=150)       # extended emission only (>= 150 pix = 940 arcsec^2)
keep = (seg.data > 0) if seg is not None else np.zeros_like(Sm, bool)
# galaxy region: where the disk model is brighter than 29 mag/arcsec^2 (the PhoSim disk replaces it)
# disk model on the stream grid as flux per arcsec^2 (the 1"/pix model has unit sum, so x 10^(-0.4 GTOT))
Dg = disk_on(ws, S0.shape) / disk_on(wd, (nd, nd)).sum() * 10 ** (-0.4 * GTOT)
with np.errstate(divide="ignore"):
    mud = np.where(Dg > 0, -2.5 * np.log10(Dg), 99)
# major/minor-axis coordinates on the stream grid
yy, xx = np.indices(S0.shape); ras, decs = ws.pixel_to_world_values(xx, yy)
xis = (ras - RA0) * np.cos(np.radians(DEC0)) * 3600; etas = (decs - DEC0) * 3600; pp = np.radians(PA)
Rs = xis * np.sin(pp) + etas * np.cos(pp); zs = xis * np.cos(pp) - etas * np.sin(pp); rgal = np.hypot(xis, etas) / 60
GAL_R, GAL_Z, RKEEP = 5.5 * HR, 90.0, 15.0
galmask = (mud < 29.0) | ((np.abs(Rs) <= GAL_R) & (np.abs(zs) <= GAL_Z))
# stream + faint halo: extended segments (>= 150 px) within 15' of the galaxy centre; corners (background
# residuals, MRF star-residual rings) excluded
St = np.where(keep & ~galmask & ~nodata & (rgal < RKEEP), np.clip(Sm, 0, None), 0.0)
gstream = -2.5 * np.log10(St.sum()) + ZP
hs2 = ws.to_header(); hs2["BUNIT"] = ("counts", "Dragonfly g counts, ZP 26.83"); hs2["ZP"] = ZP; hs2["GMAG"] = (gstream, "total g")
hs2["COMMENT"] = "van Dokkum et al. 2019 MRF-filtered g (NGC_5907_SloanG_sub.fits.gz): bkg-subtracted (64px mesh),"
hs2["COMMENT"] = "Gaussian smoothed sigma 1.5 px, kept >2 sigma segments >=150 px within 15 arcmin of NGC 5907;"
hs2["COMMENT"] = "galaxy region (mu_disk<29 or |R|<=495\", |z|<=90\") set to 0 (the PhoSim disk model replaces it)"
# PhoSim centres the image at pixel (nx/2, ny/2): record that position for the catalog
ny, nx = St.shape; rac, decc = ws.pixel_to_world_values(nx / 2, ny / 2)
fits.PrimaryHDU(St.astype(np.float32), header=hs2).writeto(f"{OUT}/stream_ngc5907_dragonfly.fits", overwrite=True)
info["stream"] = dict(source="http://www.astro.yale.edu/dokkum/outgoing/ngc5907/NGC_5907_SloanG_sub.fits.gz",
                      pix_arcsec=pix, zp=ZP, g_total=float(gstream), center_radec=[float(rac), float(decc)],
                      noise_sigma_counts_per_pix=float(sig), noise_sigma_mag_arcsec2=float(ZP - 2.5 * np.log10(sig / pix ** 2)),
                      smoothed_sigma_counts=float(sigm), threshold="2 sigma (smoothed), >=150 px",
                      kept_pixels=int((St > 0).sum()), galaxy_mask=f"disk model mu < 29 mag/arcsec^2 or (|R| <= {GAL_R}\" and |z| <= {GAL_Z}\")", region=f"within {RKEEP} arcmin of the galaxy centre",
                      faintest_kept_mag_arcsec2=float(ZP - 2.5 * np.log10(St[St > 0].min() / pix ** 2)))

# ---- stars
rows = list(csv.DictReader(open(f"{H}/download/gaia_dr3_r1.3deg_G21.csv")))
ra = np.array([float(r["ra"]) for r in rows]); dec = np.array([float(r["dec"]) for r in rows])
G = np.array([float(r["phot_g_mean_mag"]) for r in rows]); x = np.array([float(r["bp_rp"]) if r["bp_rp"] else np.nan for r in rows])
xm = np.nanmedian(x); xx = np.clip(np.where(np.isnan(x), xm, x), -0.5, 2.75)
g = G - (0.13518 - 0.46245 * xx - 0.25171 * xx ** 2 + 0.021349 * xx ** 3)
if a.chip_wcs:
    cw = json.load(open(a.chip_wcs)); wc = WCS(naxis=2); wc.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wc.wcs.crval = cw["crval"]; wc.wcs.crpix = cw["crpix"]; wc.wcs.cd = np.array(cw["cd"])
    px, py = wc.world_to_pixel_values(ra, dec); inside = (px > -0.5) & (px < cw["nx"] - 0.5) & (py > -0.5) & (py < cw["ny"] - 0.5)
    info["chip_footprint"] = "fitted chip WCS " + a.chip_wcs
else:
    xi = (ra - RA0) * np.cos(np.radians(DEC0)); eta = dec - DEC0
    inside = (np.abs(xi) <= 1.0) & (np.abs(eta) <= 0.75); info["chip_footprint"] = "2.0 x 1.5 deg box, long side along RA"
# Gaia sources on the galaxy disk itself (mu_disk < 26 mag/arcsec^2) are likely HII regions/knots of NGC 5907: dropped
Dst = disk_on(wd, (nd, nd)); pxd, pyd = wd.world_to_pixel_values(ra, dec)
ix, iy = np.round(pxd).astype(int), np.round(pyd).astype(int); ok = (ix >= 0) & (ix < nd) & (iy >= 0) & (iy < nd)
mus = np.full(len(ra), 99.0); val = np.zeros(len(ra)); val[ok] = Dst[iy[ok], ix[ok]] / Dst.sum() * 10 ** (-0.4 * GTOT)
mus[val > 0] = -2.5 * np.log10(val[val > 0]); ongal = mus < 26.0
sel = inside & ~ongal
with open(f"{OUT}/stars_gaia_dr3.csv", "w") as fh:
    fh.write("# Gaia DR3 (gaiadr3.gaia_source, G<21) inside the chip, g = G - (G-g)(BP-RP) Riello+2021 Table C.2; "
             f"no BP-RP -> median {xm:.3f}; {int((inside & ongal).sum())} sources on the galaxy disk (mu_disk<26) dropped\n")
    fh.write("source_id,ra,dec,G,bp_rp,g\n")
    for i in np.where(sel)[0]:
        fh.write(f"{rows[i]['source_id']},{ra[i]:.8f},{dec[i]:.8f},{G[i]:.4f},{rows[i]['bp_rp']},{g[i]:.4f}\n")
flux = 10 ** (-0.4 * g[sel]); fd = 10 ** (-0.4 * GTOT); fs = 10 ** (-0.4 * gstream)
info["stars"] = dict(n=int(sel.sum()), n_dropped_on_galaxy=int((inside & ongal).sum()), median_bp_rp=float(xm),
                     g_total=float(-2.5 * np.log10(flux.sum())), brightest_g=sorted(map(float, g[sel]))[:10])
tot = flux.sum() + fd + fs; o = np.sort(flux)[::-1]
info["photon_share"] = dict(disk=float(fd / tot), stream=float(fs / tot), stars=float(flux.sum() / tot),
                            brightest1=float(o[0] / tot), brightest5=float(o[:5].sum() / tot), brightest20=float(o[:20].sum() / tot),
                            stars_g_lt_10=float(flux[g[sel] < 10].sum() / tot))
json.dump(info, open(f"{OUT}/scene_info.json", "w"), indent=1)
print(json.dumps(info, indent=1))
