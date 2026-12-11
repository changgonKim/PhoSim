#!/usr/bin/env python3
"""NGC 5907 hybrid scene simulation for the MESSIER LAF-TMS (g band, 480 nm).

image(case) = scene (x) [core_PSF * (1 - f_wing)] + scene (x) wing_kernel(case)

  scene      : Sandin (2014) edge-on disk (h_r=90", z0=15", n_s=2, PA=155 deg, g=10.51)
               + schematic stellar stream (mu_g 27.6-28.8) + Gaia DR3 stars
  core_PSF   : PhoSim monochromatic 480 nm PSF (microroughness off), r < 3.8"
               (fallback: ideal Airy core if --core is not given)
  wing_kernel: diffraction envelope lambda/(pi^3 D theta^3) for theta > 3.8"
               + Harvey-Shack/ABC microroughness of M1-M3 (B_eff = B * D/d_beam)

Cases follow tab:roughness of the paper (R1-R4, W) plus 'Diffraction only'.
Images are noiseless and assume perfect sky subtraction; units are g-band flux
(mag 0 = 1) per pixel, shown as mu_g [mag/arcsec^2].
"""
import argparse, json, os
import numpy as np
from scipy import fft
from scipy.special import k1, j1
from scipy.spatial import cKDTree

AS = np.pi / 180 / 3600
RA0, DEC0 = 228.97404, 56.32878          # NGC 5907
PA = 155.0                                # deg, N through E
CASES = {  # name: (C, B[m], sigma_tot[m]) -- paper tab:roughness
    'Diffraction only': None,
    'R1 (0.5 nm)': (1.3, 1e-3, 0.58e-9),
    'R2 (1.0 nm)': (1.3, 1e-3, 1.16e-9),
    'R3 (2.0 nm)': (1.3, 1e-3, 2.32e-9),
    'R4 (5.0 nm)': (1.3, 1e-3, 5.79e-9),
    'W (WIYN shape)': (3.1, 46e-3, 1.00e-9)}
RATIOS = [1.0, 400 / 189.3, 400 / 267.7]  # M1, M2, M3: D / clear aperture (paper)
THETA_C = 3.8                              # arcsec, PhoSim diffraction core limit


def wing_kernel(theta_as, case, lam, D):
    """Wing PSF per arcsec^2 (normalized PSF; zero inside THETA_C)."""
    th = np.maximum(theta_as, 1e-3) * AS
    k = lam / (np.pi**3 * D * th**3)
    if case is not None:
        C, B, sig = case
        tis = (4 * np.pi * sig / lam)**2
        for r in RATIOS:
            Be = B * r
            u = th * Be / lam
            k = k + tis * (C - 1) / (2 * np.pi) * (Be / lam)**2 * (1 + u**2)**(-(C + 1) / 2)
    k = k * AS**2
    k[theta_as < THETA_C] = 0
    return k


def wing_fraction(case, lam, D):
    f = 2 * lam / (np.pi**2 * D * THETA_C * AS)        # diffraction beyond THETA_C
    if case is not None:
        C, B, sig = case
        tis = (4 * np.pi * sig / lam)**2
        for r in RATIOS:
            uc = THETA_C * AS * B * r / lam
            f += tis * (1 + uc**2)**(-(C - 1) / 2)
    return f


def airy_core(pix, lam, D, n=15, oversample=11):
    s = pix / oversample
    m = n * oversample
    y, x = (np.indices((m, m)) - (m - 1) / 2) * s
    v = np.pi * D * np.hypot(x, y) * AS / lam
    I = np.where(v > 0, (2 * j1(np.maximum(v, 1e-12)) / np.maximum(v, 1e-12))**2, 1.0)
    I[np.hypot(x, y) > THETA_C] = 0
    I = I.reshape(n, oversample, n, oversample).sum(axis=(1, 3))
    return I / I.sum()


def load_core(path, core_pix, pix):
    """PhoSim stamp (npy or fits) with pixel scale core_pix [arcsec] -> rebinned to pix."""
    if path.endswith('.npy'):
        a = np.load(path).astype(float)
    else:
        from astropy.io import fits
        a = fits.getdata(path).astype(float)
    a = np.clip(a, 0, None)
    cy, cx = np.unravel_index(np.argmax(a), a.shape)
    yy, xx = np.indices(a.shape)
    w = a.sum(); cy = (a * yy).sum() / w; cx = (a * xx).sum() / w
    r = np.hypot((yy - cy) * core_pix, (xx - cx) * core_pix)
    a[r > THETA_C] = 0
    n = 15
    out = np.zeros((n, n))
    iy = np.floor((yy - cy) * core_pix / pix + n / 2).astype(int)
    ix = np.floor((xx - cx) * core_pix / pix + n / 2).astype(int)
    ok = (iy >= 0) & (iy < n) & (ix >= 0) & (ix < n)
    np.add.at(out, (iy[ok], ix[ok]), a[ok])
    return out / out.sum()


def stream_model(E, N, pix):
    """Schematic NGC 5907 stream in (a, z) frame [arcmin]: a along PA, +z toward PA-90 (east side).
    CHECK: replace control points with the trace measured on the Dragonfly image."""
    pa = np.radians(PA)
    ua = np.array([np.sin(pa), np.cos(pa)])           # (E, N) unit vector along major axis (SSE)
    uz = np.array([np.sin(pa - np.pi / 2), np.cos(pa - np.pi / 2)])   # toward PA 65 (ENE)
    streams = [
        # eastern loop: leaves SE end at 1.6' from midplane, loops to ~11'
        (np.array([(5.5, 1.6), (7.0, 4.0), (6.5, 7.5), (4.0, 10.0), (0.0, 11.0),
                   (-4.0, 10.0), (-7.0, 7.5), (-8.5, 4.5)]), 27.6, 28.3, 0.5),
        # fainter western stream (published mu_g ~ 28.8)
        (np.array([(-6.0, -1.5), (-8.5, -3.5), (-11.0, -4.5), (-13.5, -4.0)]), 28.8, 28.8, 0.5)]
    I = np.zeros_like(E)
    pts_EN = np.stack([E.ravel(), N.ravel()], 1)
    for ctrl, mu0, mu1, w in streams:
        t = np.linspace(0, 1, len(ctrl))
        tt = np.linspace(0, 1, 2000)
        a = np.interp(tt, t, ctrl[:, 0]); z = np.interp(tt, t, ctrl[:, 1])
        # smooth the polyline
        ker = np.ones(101) / 101
        a = np.convolve(np.pad(a, 50, mode='edge'), ker, 'valid')
        z = np.convolve(np.pad(z, 50, mode='edge'), ker, 'valid')
        curve = (np.outer(a * 60, ua) + np.outer(z * 60, uz))
        d, idx = cKDTree(curve).query(pts_EN, distance_upper_bound=6 * w * 60)
        ok = np.isfinite(d)
        mu = mu0 + (mu1 - mu0) * tt[np.minimum(idx, len(tt) - 1)]
        sb = np.zeros(len(d))
        sb[ok] = 10**(-0.4 * mu[ok]) * np.exp(-0.5 * (d[ok] / (w * 60))**2)
        I += sb.reshape(E.shape) * pix**2
    return I


def disk_model(E, N, pix, gmag=10.51, h=90.0, z0=15.0, ns=2):
    pa = np.radians(PA)
    a = E * np.sin(pa) + N * np.cos(pa)
    z = E * np.sin(pa - np.pi / 2) + N * np.cos(pa - np.pi / 2)
    rr = np.abs(a) / h
    I = np.where(rr > 0, rr * k1(np.maximum(rr, 1e-12)), 1.0) * \
        2**(-2 / ns) / np.cosh(np.clip(ns * z / z0, -700, 700))**(2 / ns)
    return I * 10**(-0.4 * gmag) / I.sum()


def stars_model(path, shape, pix, half_as, gmax):
    img = np.zeros(shape)
    if path is None:
        return img, 0
    d = np.genfromtxt(path, delimiter=',', names=True, dtype=None, encoding=None)
    ra, dec = np.radians(d['ra']), np.radians(d['dec'])
    r0, d0 = np.radians(RA0), np.radians(DEC0)
    cosc = np.sin(d0) * np.sin(dec) + np.cos(d0) * np.cos(dec) * np.cos(ra - r0)
    xi = np.cos(dec) * np.sin(ra - r0) / cosc / AS        # east, arcsec
    eta = (np.cos(d0) * np.sin(dec) - np.sin(d0) * np.cos(dec) * np.cos(ra - r0)) / cosc / AS
    G = d['phot_g_mean_mag'].astype(float)
    x = np.array(d['bp_rp'], dtype=float)
    g = np.where(np.isfinite(x), G - 0.13518 + 0.46245 * x + 0.25171 * x**2 - 0.021349 * x**3, G + 0.4)
    n = shape[0]
    fx = xi / pix + n / 2; fy = eta / pix + n / 2
    keep = np.isfinite(g) & (g < gmax) & (fx >= 0) & (fx < n - 1) & (fy >= 0) & (fy < n - 1)
    # drop Gaia sources inside the galaxy disk (HII regions etc.): within 7.5' x 1' of the disk
    pa = np.radians(PA)
    a = xi * np.sin(pa) + eta * np.cos(pa); z = xi * np.sin(pa - np.pi / 2) + eta * np.cos(pa - np.pi / 2)
    keep &= ~((np.abs(a) < 450) & (np.abs(z) < 60) & (G > 15))
    fx, fy, f = fx[keep], fy[keep], 10**(-0.4 * g[keep])
    ix, iy = np.floor(fx).astype(int), np.floor(fy).astype(int)
    tx, ty = fx - ix, fy - iy
    for dy, dx, w in ((0, 0, (1 - tx) * (1 - ty)), (0, 1, tx * (1 - ty)), (1, 0, (1 - tx) * ty), (1, 1, tx * ty)):
        np.add.at(img, (iy + dy, ix + dx), f * w)
    return img, int(keep.sum())


def conv_fft(img_F, kern, M, N):
    return fft.irfft2(img_F * fft.rfft2(fft.ifftshift(kern), workers=-1), s=(M, M), workers=-1)[:N, :N]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--stars', help='Gaia CSV: ra,dec,phot_g_mean_mag,bp_rp')
    p.add_argument('--core', help='PhoSim PSF stamp (.npy or .fits), microroughness off')
    p.add_argument('--core-pix', type=float, help='arcsec per pixel of --core')
    p.add_argument('--pix', type=float, default=2.0, help='scene pixel [arcsec]')
    p.add_argument('--scene', type=float, default=120.0, help='scene width [arcmin]')
    p.add_argument('--show', type=float, default=36.0, help='displayed width [arcmin]')
    p.add_argument('--lam', type=float, default=480e-9)
    p.add_argument('--D', type=float, default=0.4)
    p.add_argument('--gmax', type=float, default=21.0)
    p.add_argument('--out', default='ngc5907_out')
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    N = int(round(a.scene * 60 / a.pix)) // 2 * 2
    E, Nn = (np.indices((N, N))[::-1] - N // 2) * a.pix          # E = x index, N = y index
    E = E.astype(np.float32); Nn = Nn.astype(np.float32)
    disk = disk_model(E, Nn, a.pix)
    stream = stream_model(E, Nn, a.pix)
    stars, nst = stars_model(a.stars, (N, N), a.pix, a.scene * 30, a.gmax)
    scene = disk + stream + stars
    print(f'scene {N}x{N} px at {a.pix}"; {nst} stars; disk g={-2.5*np.log10(disk.sum()):.2f}')

    core = load_core(a.core, a.core_pix, a.pix) if a.core else airy_core(a.pix, a.lam, a.D)
    M = 2 * N
    yy, xx = (np.indices((M, M)) - M // 2) * a.pix
    th = np.hypot(xx, yy).astype(np.float32)
    del yy, xx

    def padF(img):
        P = np.zeros((M, M), np.float32); P[:N, :N] = img
        return fft.rfft2(P, workers=-1)
    Fscene, Fdisk = padF(scene), padF(disk)
    ck = np.zeros((M, M), np.float32)
    c = core.shape[0] // 2
    ck[M // 2 - c:M // 2 + c + 1, M // 2 - c:M // 2 + c + 1] = core
    core_img = conv_fft(Fscene, ck, M, N)
    del ck

    s0 = N // 2 - int(a.show * 30 / a.pix); s1 = N // 2 + int(a.show * 30 / a.pix)
    res, table = {}, {}
    for name, case in CASES.items():
        fw = wing_fraction(case, a.lam, a.D)
        K = wing_kernel(th, case, a.lam, a.D).astype(np.float32) * a.pix**2
        scat = conv_fft(Fscene, K, M, N)
        scat_disk = conv_fft(Fdisk, K, M, N)
        total = core_img * (1 - fw) + scat
        res[name] = dict(total=total[s0:s1, s0:s1], scat=scat[s0:s1, s0:s1])
        # validation: disk-only scattered light along the minor axis (east side), cf. tab:budget
        pa = np.radians(PA - 90)
        vals = []
        for zam in (1.6, 2, 5, 10):
            e, n_ = zam * 60 * np.sin(pa), zam * 60 * np.cos(pa)
            j, i = int(round(e / a.pix)) + N // 2, int(round(n_ / a.pix)) + N // 2
            vals.append(float(-2.5 * np.log10(scat_disk[i - 1:i + 2, j - 1:j + 2].mean() / a.pix**2)))
        table[name] = dict(wing_fraction=float(fw), mu_disk_scat_z=dict(zip(['1.6', '2', '5', '10'], vals)))
        print(f'{name:17s} f_wing={fw:.4f}  mu(|z|=1.6,2,5,10)=' + ' '.join(f'{v:.2f}' for v in vals))
        del K, scat, scat_disk
    truth = (disk + stream)[s0:s1, s0:s1]
    np.savez_compressed(os.path.join(a.out, 'ngc5907_hybrid_g480.npz'), pix=a.pix,
                        truth=truth.astype(np.float32), stream=stream[s0:s1, s0:s1].astype(np.float32),
                        **{f'total_{i}': r['total'].astype(np.float32) for i, r in enumerate(res.values())},
                        **{f'scat_{i}': r['scat'].astype(np.float32) for i, r in enumerate(res.values())},
                        names=np.array(list(res)))
    json.dump(dict(pix=a.pix, lam=a.lam, cases={k: (list(v) if v else None) for k, v in CASES.items()},
                   ratios=RATIOS, theta_core=THETA_C, n_stars=nst, core=a.core or 'airy', table=table),
              open(os.path.join(a.out, 'ngc5907_hybrid_g480.json'), 'w'), indent=1)
    make_figures(res, stream[s0:s1, s0:s1], a.pix, a.out)


def make_figures(res, stream, pix, out):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    n = stream.shape[0]
    ext = [-n / 2 * pix / 60, n / 2 * pix / 60, -n / 2 * pix / 60, n / 2 * pix / 60]   # columns = +E
    mu = lambda I: -2.5 * np.log10(np.clip(I, 1e-30, None) / pix**2)
    smask = mu(stream) < 29.3
    for kind, vmin, vmax, fname, lab in (
            ('total', 24.0, 31.0, 'fig_ngc5907_images_g480.png', r'$\mu_g$ (image)'),
            ('scat', 26.0, 34.0, 'fig_ngc5907_scattered_g480.png', r'$\mu_g$ (scattered light only)')):
        fig, axs = plt.subplots(2, 3, figsize=(12, 8.4), sharex=True, sharey=True, constrained_layout=True)
        for ax, (name, r) in zip(axs.flat, res.items()):
            im = ax.imshow(mu(r[kind]), origin='lower', extent=ext, cmap='gray', vmin=vmin, vmax=vmax)
            if kind == 'scat':
                cs = ax.contour(mu(r[kind]), levels=[29.8], colors='C1', linewidths=1.0,
                                origin='lower', extent=ext)
                ax.contour(smask.astype(float), levels=[0.5], colors='C0', linewidths=0.6,
                           linestyles='--', origin='lower', extent=ext)
            ax.set_title(name, fontsize=11)
        axs[0, 0].invert_xaxis()   # East to the left (shared x)
        for ax in axs[-1]: ax.set_xlabel(r'$\Delta$RA (arcmin, E left)')
        for ax in axs[:, 0]: ax.set_ylabel(r'$\Delta$Dec (arcmin)')
        fig.colorbar(im, ax=axs, shrink=0.8, label=lab)
        if kind == 'scat':
            fig.suptitle('orange: scattered light = 29.8 mag arcsec$^{-2}$;  blue dashed: stream footprint',
                         fontsize=10)
        fig.savefig(os.path.join(out, fname), dpi=150)
        plt.close(fig)


if __name__ == '__main__':
    main()
