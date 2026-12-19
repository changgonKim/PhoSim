#!/usr/bin/env python3
"""Fit a TAN WCS to a PhoSim NGC 5907 image from the Gaia stars of the catalog, and check the disk PA.
Usage: fit_wcs.py IMAGE.fits.gz OUT_JSON
Finds the axis orientation (4 sign choices x swap) that best matches bright Gaia stars to image peaks, then fits a
TAN WCS (astropy fit_wcs_from_points) to matched stars (flux-weighted centroids). Reports rms residuals and the disk
position angle measured from second moments of the image near the galaxy, converted to sky PA with the fitted WCS."""
import csv, json, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.ndimage import maximum_filter
H = sys.path[0]; RA0, DEC0 = 228.9740, 56.3288; PAS = 20 * 0.17189
d = fits.getdata(sys.argv[1]).astype(float); ny, nx = d.shape; print("image", nx, "x", ny)
st = [r for r in csv.DictReader(l for l in open(f"{H}/scene/stars_gaia_dr3.csv") if not l.startswith("#"))]
ra = np.array([float(r["ra"]) for r in st]); dec = np.array([float(r["dec"]) for r in st]); g = np.array([float(r["g"]) for r in st])
xi = (ra - RA0) * np.cos(np.radians(DEC0)) * 3600 / PAS; eta = (dec - DEC0) * 3600 / PAS
br = g < 13.5
pk = (d == maximum_filter(d, 7)) & (d > np.percentile(d[d > 0], 99.5) if (d > 0).sum() else 0)
py, px = np.nonzero(pk); order = np.argsort(d[py, px])[::-1][:300]; py, px = py[order], px[order]
best = None
for swap in (False, True):
    for sx in (1, -1):
        for sy in (1, -1):
            a, b = (eta, xi) if swap else (xi, eta)
            X = (nx - 1) / 2 + sx * a[br]; Y = (ny - 1) / 2 + sy * b[br]
            dd = np.hypot(X[:, None] - px[None], Y[:, None] - py[None]).min(1)
            n = (dd < 3).sum()
            if best is None or n > best[0]: best = (n, swap, sx, sy)
n, swap, sx, sy = best; print(f"best orientation: swap {swap}, sx {sx}, sy {sy}: {n}/{br.sum()} bright stars within 3 px")
a, b = (eta, xi) if swap else (xi, eta)
X0 = (nx - 1) / 2 + sx * a; Y0 = (ny - 1) / 2 + sy * b
sel = (g < 15) & (X0 > 10) & (X0 < nx - 11) & (Y0 > 10) & (Y0 < ny - 11)
xs, ys, rs, ds = [], [], [], []
for i in np.where(sel)[0]:
    ix, iy = int(round(X0[i])), int(round(Y0[i])); cut = d[iy - 4:iy + 5, ix - 4:ix + 5]
    if cut.sum() <= 20: continue
    jy, jx = np.unravel_index(cut.argmax(), cut.shape); cx, cy = ix - 4 + jx, iy - 4 + jy
    c2 = d[cy - 2:cy + 3, cx - 2:cx + 3]; yy, xx = np.mgrid[-2:3, -2:3]
    xs.append(cx + (c2 * xx).sum() / c2.sum()); ys.append(cy + (c2 * yy).sum() / c2.sum()); rs.append(ra[i]); ds.append(dec[i])
xs, ys = np.array(xs), np.array(ys); sc = SkyCoord(rs, ds, unit="deg")
w = fit_wcs_from_points((xs, ys), sc, projection="TAN", proj_point=SkyCoord(RA0, DEC0, unit="deg"))
px2, py2 = w.world_to_pixel(sc); res = np.hypot(px2 - xs, py2 - ys); ok = res < 3 * np.median(res) + 0.3
w = fit_wcs_from_points((xs[ok], ys[ok]), sc[ok], projection="TAN", proj_point=SkyCoord(RA0, DEC0, unit="deg"))
px2, py2 = w.world_to_pixel(sc[ok]); res = np.hypot(px2 - xs[ok], py2 - ys[ok])
cd = w.wcs.cd if w.wcs.has_cd() else w.wcs.get_pc() * w.wcs.cdelt[:, None]
scale = np.sqrt(abs(np.linalg.det(cd))) * 3600; rot = np.degrees(np.arctan2(cd[1, 0], cd[1, 1]))
print(f"WCS fit: {ok.sum()} stars, rms residual {np.sqrt(np.mean(res**2)):.3f} px; pixel scale {scale:.4f}\"; det(CD) {np.linalg.det(cd):+.3e} "
      f"({'standard N-up/E-left parity' if np.linalg.det(cd) < 0 else 'flipped parity'}); CD {cd.tolist()}")
gx, gy = w.world_to_pixel(SkyCoord(RA0, DEC0, unit="deg")); print(f"galaxy centre at pixel ({gx:.1f}, {gy:.1f})")
# disk PA from second moments within 300" of the centre (stars masked by sigma clipping of bright peaks)
yy, xx = np.indices(d.shape); rr = np.hypot(xx - gx, yy - gy) * scale; m = (rr < 300)
dm = np.where(m, d, 0); dm = np.minimum(dm, np.percentile(dm[m], 99.0))
mx = (dm * (xx - gx)).sum() / dm.sum(); my = (dm * (yy - gy)).sum() / dm.sum()
cxx = (dm * (xx - gx - mx) ** 2).sum(); cyy = (dm * (yy - gy - my) ** 2).sum(); cxy = (dm * (xx - gx - mx) * (yy - gy - my)).sum()
ang = 0.5 * np.arctan2(2 * cxy, cxx - cyy)                      # major-axis direction in pixel frame
p1 = w.pixel_to_world(gx, gy); p2 = w.pixel_to_world(gx + 50 * np.cos(ang), gy + 50 * np.sin(ang))
pa = p1.position_angle(p2).deg % 180
print(f"disk major axis: pixel-frame angle {np.degrees(ang):.1f} deg; sky PA {pa:.1f} deg (input 155)")
json.dump(dict(crval=w.wcs.crval.tolist(), crpix=w.wcs.crpix.tolist(), cd=cd.tolist(), nx=nx, ny=ny,
               rms_px=float(np.sqrt(np.mean(res ** 2))), nstars=int(ok.sum()), scale_arcsec=float(scale),
               orientation=dict(swap=bool(swap), sx=int(sx), sy=int(sy)), disk_pa_measured=float(pa),
               galaxy_pixel=[float(gx), float(gy)]), open(sys.argv[2], "w"), indent=1)
