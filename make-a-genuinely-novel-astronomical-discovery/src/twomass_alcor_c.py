"""Recover the Alcor companion candidate in the 1999 2MASS Atlas images.

The source lies on the bright vertical streak that Alcor leaves along the scan
direction, which is why it is absent from the 2MASS Point Source Catalog.  We model
the streak + halo as a smooth function of y in every image column (fitted outside a
window around the source), subtract it, and then measure a centroid and aperture
photometry.  The photometric zero point and the astrometric zero point are tied to
2MASS PSC stars measured in exactly the same way on the same tile.
"""
import os, io, glob, json, warnings
import numpy as np, pandas as pd, requests
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
HERE = os.path.dirname(__file__)
IMG = os.path.join(HERE, "..", "data", "alcor", "img")
OUT = os.path.join(HERE, "..", "out")
RA0, DEC0, PMRA, PMDEC, EP0 = 201.307924, 54.996947, 114.553657, -11.605951, 2017.5
EPOCH_2MASS = 1999.2533        # 1999-04-03 (from the scan directory name 990403n)


def predict(t):
    return RA0 + PMRA * (t - EP0) / 3.6e6 / np.cos(np.deg2rad(DEC0)), DEC0 + PMDEC * (t - EP0) / 3.6e6


def centroid(img, x, y, box=3, iters=6):
    for _ in range(iters):
        xi, yi = int(round(x)), int(round(y))
        sub = img[yi - box:yi + box + 1, xi - box:xi + box + 1].copy()
        sub -= np.nanmedian(np.concatenate([sub[0], sub[-1], sub[:, 0], sub[:, -1]]))
        sub = np.clip(sub, 0, None)
        yy, xx = np.mgrid[yi - box:yi + box + 1, xi - box:xi + box + 1]
        s = sub.sum()
        if s <= 0: return np.nan, np.nan
        x, y = (sub * xx).sum() / s, (sub * yy).sum() / s
    return x, y


def aper(img, x, y, r=3.0, rin=6.0, rout=10.0):
    yy, xx = np.indices(img.shape); rr = np.hypot(xx - x, yy - y)
    sky = img[(rr > rin) & (rr < rout)]
    med = np.nanmedian(sky); sig = 1.4826 * np.nanmedian(np.abs(sky - med))
    m = rr <= r
    return (img[m] - med).sum(), sig * np.sqrt(m.sum() * (1 + m.sum() / sky.size))


def destreak(img, xs, ys, halfx=14, below=14, above=34, mask=6, deg=3):
    """Fit a polynomial in y to each column near the source (source rows masked) and subtract.

    The window is asymmetric because Alcor's saturated core starts ~20 rows below the source.
    """
    out = img.copy(); xi, yi = int(round(xs)), int(round(ys))
    rows = np.arange(yi - below, yi + above + 1); keep = np.abs(rows - yi) > mask
    for c in range(xi - halfx, xi + halfx + 1):
        col = img[rows, c]
        good = keep & np.isfinite(col)
        p = np.polyfit(rows[good] - yi, col[good], deg)
        out[rows, c] = col - np.polyval(p, rows - yi)
    return out


def psc(ra, dec, rad=0.09):
    q = (f"SELECT ra,dec,j_m,j_cmsig,h_m,h_cmsig,k_m,k_cmsig,ph_qual,cc_flg FROM fp_psc "
         f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad}))=1")
    r = requests.get("https://irsa.ipac.caltech.edu/TAP/sync", params={"QUERY": q, "FORMAT": "csv"}, timeout=180)
    return pd.read_csv(io.StringIO(r.text))


def main():
    ra_p, dec_p = predict(EPOCH_2MASS)
    stars = psc(RA0, DEC0)
    res = {}
    for f in sorted(glob.glob(os.path.join(IMG, "2mass_*.fits"))):
        band = os.path.basename(f).split("_")[1]
        hdu = fits.open(f)[0]; img = hdu.data.astype(float); w = WCS(hdu.header)
        zp = hdu.header["MAGZP"]
        xs, ys = map(float, w.all_world2pix(ra_p, dec_p, 0))
        clean = destreak(img, xs, ys)
        xc, yc = centroid(clean, xs, ys)
        flux, ferr = aper(clean, xc, yc)
        # reference stars: same aperture photometry + centroids on the untouched image
        col = {"j": "j_m", "h": "h_m", "k": "k_m"}[band]
        ref = []
        for _, s in stars.iterrows():
            if not (s.ph_qual[{"j": 0, "h": 1, "k": 2}[band]] in "AB" and s.cc_flg[{"j": 0, "h": 1, "k": 2}[band]] == "0"): continue
            if not (8.5 < s[col] < 14.5): continue
            x, y = map(float, w.all_world2pix(s.ra, s.dec, 0))
            if not (15 < x < img.shape[1] - 15 and 15 < y < img.shape[0] - 15): continue
            cx, cy = centroid(img, x, y)
            if not np.isfinite(cx) or np.hypot(cx - x, cy - y) > 1.5: continue
            fl, fe = aper(img, cx, cy)
            if fl <= 0: continue
            ref.append((s[col], -2.5 * np.log10(fl), cx - x, cy - y))
        ref = np.array(ref)
        off = np.median(ref[:, 0] - ref[:, 1]); scat = 1.4826 * np.median(np.abs(ref[:, 0] - ref[:, 1] - off))
        dx, dy = np.median(ref[:, 2]), np.median(ref[:, 3])
        ex, ey = (1.4826 * np.median(np.abs(ref[:, 2] - dx)), 1.4826 * np.median(np.abs(ref[:, 3] - dy)))
        mag = -2.5 * np.log10(flux) + off
        merr = np.hypot(1.0857 * ferr / flux, scat / np.sqrt(len(ref)))
        ra_m, dec_m = w.all_pix2world(xc - dx, yc - dy, 0)
        d_pred = ((ra_m - ra_p) * np.cos(np.deg2rad(dec_p)) * 3600, (dec_m - dec_p) * 3600)
        d_fix = ((ra_m - RA0) * np.cos(np.deg2rad(DEC0)) * 3600, (dec_m - DEC0) * 3600)
        res[band] = dict(mag=float(mag), mag_err=float(merr), snr=float(flux / ferr), n_ref=len(ref), zp_header=float(zp),
                         zp_fit=float(off), zp_scatter=float(scat), ra=float(ra_m), dec=float(dec_m),
                         ref_centroid_scatter_arcsec=(float(ex), float(ey)),
                         offset_from_predicted_arcsec=tuple(map(float, d_pred)),
                         offset_from_2017p5_position_arcsec=tuple(map(float, d_fix)))
        print(band, json.dumps(res[band]))
        fits.writeto(os.path.join(IMG, f"2mass_{band}_destreaked.fits"), clean, hdu.header, overwrite=True)
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(epoch=EPOCH_2MASS, predicted=(ra_p, dec_p), bands=res), open(os.path.join(OUT, "alcor_c_2mass.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
