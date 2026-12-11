import numpy as np, json, sys

def metrics(img, half=60):
    img = np.asarray(img, float)
    tot = img.sum()
    py, px = np.unravel_index(np.argmax(img), img.shape)
    yy, xx = np.indices(img.shape)
    m = (xx - px) ** 2 + (yy - py) ** 2 <= half ** 2
    cx = (img * xx)[m].sum() / img[m].sum()
    cy = (img * yy)[m].sum() / img[m].sum()
    r = np.hypot(xx - cx, yy - cy)
    radii = np.arange(0.5, 80.5, 0.5)
    ee = np.array([img[r <= R].sum() / tot for R in radii])
    def rad_at(f):
        return float(np.interp(f, ee, radii))
    ix, iy = int(round(cx)), int(round(cy))
    pk = img[iy, ix]
    xs = img[iy, ix - half:ix + half + 1] / pk
    ys = img[iy - half:iy + half + 1, ix] / pk
    def fwhm(s):
        c = half
        def edge(side):
            k = c
            while 0 < k < len(s) - 1 and s[k] >= 0.5:
                k += side
            a, b = s[k - side], s[k]
            return (k - side) + side * (a - 0.5) / (a - b)
        return float(edge(1) - edge(-1))
    return dict(cx=float(cx), cy=float(cy), fwhm_x=fwhm(xs), fwhm_y=fwhm(ys),
                ee50=rad_at(0.5), ee80=rad_at(0.8), ee90=rad_at(0.9),
                radii=radii.tolist(), ee=ee.round(5).tolist(),
                xslice=xs.round(5).tolist(), yslice=ys.round(5).tolist())

if __name__ == "__main__":
    from astropy.io import fits
    d = fits.getdata(sys.argv[1])
    res = metrics(d)
    print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in res.items()}))
