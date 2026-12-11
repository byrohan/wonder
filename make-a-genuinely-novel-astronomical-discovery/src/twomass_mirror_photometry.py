"""Model-free 2MASS photometry of the Alcor companion: subtract the image rotated by 180 degrees about Alcor.

Diffraction spikes and the halo of a star are nearly point-symmetric about it, so the image minus its own
180-degree rotation about Alcor removes them with almost no fitted model.  In these images the southern
spike is 10-25 % brighter than the northern one, so the rotated image is multiplied by one scale factor
(plus a constant), fitted on the spike pixels around the companion with the companion masked.  The centre
of rotation is refined the same way.  The zero point is the one already tied to 2MASS catalogue stars in
twomass_alcor_c.py (same aperture).  This is independent of the column-polynomial model used there.
"""
import os, json, glob
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from twomass_alcor_c import IMG, OUT, EPOCH_2MASS, predict, aper, centroid

ALCOR = dict(ra=201.30640764, dec=54.98795966, pmra=120.21, pmdec=-16.04, epoch=1991.25)     # Hipparcos 2007


def rotated(img, cx, cy):
    yy, xx = np.indices(img.shape)
    return map_coordinates(img, [2 * cy - yy, 2 * cx - xx], order=1, mode="constant", cval=np.nan)


def scaled_difference(img, cx, cy, near):
    """img - (f * rotated + c), with f and c fitted by least squares on the `near` pixels."""
    rot = rotated(img, cx, cy)
    ok = near & np.isfinite(rot) & np.isfinite(img)
    A = np.vstack([rot[ok], np.ones(ok.sum())]).T
    (f, c), *_ = np.linalg.lstsq(A, img[ok], rcond=None)
    d = img - (f * rot + c)
    return d, float(f), float(np.sqrt(np.mean(d[ok] ** 2)))


def main():
    ra_p, dec_p = predict(EPOCH_2MASS)
    dt = EPOCH_2MASS - ALCOR["epoch"]
    ra_a = ALCOR["ra"] + ALCOR["pmra"] * dt / 3.6e6 / np.cos(np.deg2rad(ALCOR["dec"])); dec_a = ALCOR["dec"] + ALCOR["pmdec"] * dt / 3.6e6
    zps = json.load(open(os.path.join(OUT, "alcor_c_2mass.json")))["bands"]
    res = {}
    for f in sorted(glob.glob(os.path.join(IMG, "2mass_?_99*.fits"))):
        band = os.path.basename(f).split("_")[1]
        hdu = fits.open(f)[0]; img = hdu.data.astype(float); w = WCS(hdu.header)
        xs, ys = map(float, w.all_world2pix(ra_p, dec_p, 0)); xa, ya = map(float, w.all_world2pix(ra_a, dec_a, 0))
        yy, xx = np.indices(img.shape)
        near = (np.abs(xx - xs) < 12) & (np.abs(yy - ys) < 12) & (np.hypot(xx - xs, yy - ys) > 5)    # spike around the companion, companion masked
        best = None
        for dx in np.arange(-2.0, 2.01, 0.1):                # the spike runs along y, so only the x centre matters; y is scanned coarsely
            for dy in np.arange(-2.0, 2.01, 0.5):
                d, f, s = scaled_difference(img, xa + dx, ya + dy, near)
                if best is None or s < best[0]: best = (s, dx, dy, f)
        trials = []
        for ddx in (-0.2, -0.1, 0.0, 0.1, 0.2):              # sensitivity to the adopted centre
            d, _, _ = scaled_difference(img, xa + best[1] + ddx, ya + best[2], near)
            xc, yc = centroid(d, xs, ys)
            if not np.isfinite(xc) or np.hypot(xc - xs, yc - ys) > 2.5: xc, yc = xs, ys
            fl, fe = aper(d, xc, yc)
            trials.append((ddx, fl, fe, xc, yc))
            if ddx == 0.0:
                diff = d; flux, ferr, x0, y0 = fl, fe, xc, yc
        mags = [-2.5 * np.log10(t[1]) + zps[band]["zp_fit"] for t in trials if t[1] > 0]
        # the mirrored spot south of Alcor must be empty in the original image for the subtraction to be clean
        xm, ym = 2 * (xa + best[1]) - xs, 2 * (ya + best[2]) - ys
        ra_m, dec_m = w.all_pix2world(x0, y0, 0)
        res[band] = dict(mag=float(-2.5 * np.log10(flux) + zps[band]["zp_fit"]), mag_err_stat=float(1.0857 * ferr / flux), snr=float(flux / ferr),
                         mag_range_for_centre_shift_of_0p2px=(float(min(mags)), float(max(mags))),
                         centre_shift_from_hipparcos_px=(float(best[1]), float(best[2])), residual_rms_near_companion=float(best[0]),
                         north_south_spike_scale=float(best[3]),
                         offset_from_predicted_arcsec=(float((ra_m - ra_p) * np.cos(np.deg2rad(dec_p)) * 3600), float((dec_m - dec_p) * 3600)),
                         mirrored_spot_pixel=(float(xm), float(ym)), image_shape=img.shape,
                         destreak_mag=zps[band]["mag"])
        print(band, json.dumps(res[band]))
        fits.writeto(os.path.join(IMG, f"2mass_{band}_mirror_subtracted.fits"), diff, hdu.header, overwrite=True)
    json.dump(res, open(os.path.join(OUT, "alcor_c_2mass_mirror.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
