"""Finder / confirmation figure for the Alcor companion candidate from archival images.

Marks the position predicted from the Gaia DR4 proper motion at each image's epoch.
Run src/fetch_alcor_images.py first.
"""
import os, glob, warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.visualization import ZScaleInterval, ImageNormalize, AsinhStretch

warnings.simplefilter("ignore", FITSFixedWarning)
HERE = os.path.dirname(__file__)
IMG = os.path.join(HERE, "..", "data", "alcor", "img")
FIG = os.path.join(HERE, "..", "figures")
RA0, DEC0, PMRA, PMDEC, EP0 = 201.307924, 54.996947, 114.553657, -11.605951, 2017.5
ALCOR = dict(ra=201.307387, dec=54.987832, pmra=120.21, pmdec=-16.04, ep=2017.5)


def predict(t, ra=RA0, dec=DEC0, pmra=PMRA, pmdec=PMDEC, ep=EP0):
    return ra + pmra * (t - ep) / 3.6e6 / np.cos(np.deg2rad(dec)), dec + pmdec * (t - ep) / 3.6e6


def panel(ax, data, wcs, title, epoch, half=22.0, zoom=True):
    ra, dec = predict(epoch)
    x, y = wcs.all_world2pix(ra, dec, 0)
    scale = np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600.0     # arcsec / pix
    h = half / scale if zoom else None
    if zoom:
        x0, x1, y0, y1 = int(x - h), int(x + h), int(y - h), int(y + h)
        sub = data[max(y0, 0):y1, max(x0, 0):x1]
        ext = (max(x0, 0) - 0.5, x1 - 0.5, max(y0, 0) - 0.5, y1 - 0.5)
    else:
        sub, ext = data, (-0.5, data.shape[1] - 0.5, -0.5, data.shape[0] - 0.5)
    good = np.isfinite(sub)
    norm = ImageNormalize(sub[good], interval=ZScaleInterval(contrast=0.15), stretch=AsinhStretch(0.3))
    ax.imshow(sub, origin="lower", cmap="gray_r", norm=norm, extent=ext, interpolation="nearest")
    r = 2.5 / scale
    ax.add_patch(plt.Circle((x, y), r, fill=False, color="tab:red", lw=1.2))
    if not zoom:
        ax_, ay_ = wcs.all_world2pix(*predict(epoch, **ALCOR), 0)
        ax.plot([ax_], [ay_], marker="+", color="tab:blue", ms=12)
        ax.add_patch(plt.Circle((x, y), 4 / scale, fill=False, color="tab:red", lw=1.2))
    ax.set_title(f"{title}  ({epoch:.1f})", fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
    # 10 arcsec scale bar
    xa, ya = ext[0] + 0.08 * (ext[1] - ext[0]), ext[2] + 0.08 * (ext[3] - ext[2])
    ax.plot([xa, xa + 10 / scale], [ya, ya], color="k", lw=2)
    ax.text(xa, ya + 0.03 * (ext[3] - ext[2]), '10"', fontsize=7)
    return x, y, scale


def load(name):
    hd = fits.open(os.path.join(IMG, name))
    h = next(x for x in hd if x.data is not None)
    return h.data.astype(float), h.header


def main():
    items = []
    for b, ep in zip("grizy", (2012.3, 2012.3, 2012.3, 2011.3, 2012.3)):
        d, h = load(f"ps1_{b}.fits"); items.append((d, WCS(h), f"Pan-STARRS1 {b}", ep))
    for f in sorted(glob.glob(os.path.join(IMG, "2mass_*.fits"))):
        d, h = load(os.path.basename(f)); b = os.path.basename(f).split("_")[1].upper()
        items.append((d, WCS(h), f"2MASS {b if b != 'K' else 'Ks'}", 1999.25))
    for lay, bands in (("ls-dr9-north", "grz"),):
        d, h = load(f"legacy_{lay}.fits"); w = WCS(h).celestial
        for i, b in enumerate(bands):
            if np.isfinite(d[i]).any() and np.nanstd(d[i]) > 0:
                items.append((d[i], w, f"Legacy DR9 {b}", 2016.5))
    n = len(items); ncol = 4; nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 3.2 * nrow))
    for ax in axes.ravel(): ax.axis("off")
    for ax, (d, w, t, ep) in zip(axes.ravel(), items):
        ax.axis("on"); panel(ax, d, w, t, ep)
    fig.suptitle("Gaia DR4 1565090038328509696: red circle = position predicted from the Gaia DR4 proper motion (r = 2.5\")\n"
                 "North up, East left; Alcor is 33\" to the south, off the bottom of each panel", fontsize=10)
    fig.tight_layout(); os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, "alcor_c_archival_zoom.png"), dpi=130)
    # wide view (PS1 y and z) showing Alcor and the companion
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
    for ax, name, ep in zip(axes, ("ps1_g.fits", "ps1_z.fits", "ps1_y.fits"), (2012.3, 2011.3, 2012.3)):
        d, h = load(name); panel(ax, d, WCS(h), "Pan-STARRS1 " + name[4], ep, zoom=False)
    fig.suptitle("Alcor (blue +) and the co-moving ultracool companion (red circle), Pan-STARRS1 stacks", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "alcor_c_wide.png"), dpi=110)
    print("wrote figures")


def twomass_figure():
    """2MASS 1999 images before/after removing Alcor's streak (needs twomass_alcor_c.py to have run)."""
    import json
    r = json.load(open(os.path.join(HERE, "..", "out", "alcor_c_2mass.json"))); rp, dp = r["predicted"]
    fig, axes = plt.subplots(2, 3, figsize=(9.5, 6.6))
    for j, b in enumerate("jhk"):
        raw = glob.glob(os.path.join(IMG, f"2mass_{b}_9*.fits"))[0]
        for i, name in enumerate((raw, os.path.join(IMG, f"2mass_{b}_destreaked.fits"))):
            h = fits.open(name)[0]; w = WCS(h.header)
            x, y = map(float, w.all_world2pix(rp, dp, 0)); xi, yi = int(round(x)), int(round(y))
            sub = h.data[yi - 12:yi + 13, xi - 12:xi + 13]
            if i == 0:
                lo, hi = np.nanpercentile(sub, [5, 99.7])
            else:
                edge = np.concatenate([sub[:5].ravel(), sub[-5:].ravel()]); sg = 1.4826 * np.median(np.abs(edge - np.median(edge)))
                lo, hi = -4 * sg, 25 * sg
            ax = axes[i, j]
            ax.imshow(sub, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, extent=(xi - 12.5, xi + 12.5, yi - 12.5, yi + 12.5), interpolation="nearest")
            ax.add_patch(plt.Circle((x, y), 2.5, fill=False, color="tab:red", lw=1.2))
            x2, y2 = map(float, w.all_world2pix(RA0, DEC0, 0)); ax.plot([x2], [y2], "x", color="tab:blue", ms=8, mew=1.5)
            ax.set_title(f"2MASS {'Ks' if b == 'k' else b.upper()} 1999.25, " + ("original" if i == 0 else "streak removed"), fontsize=9)
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle('2MASS Atlas images, 25" x 25", N up, E left. Red circle: position predicted for 1999.25 from the Gaia DR4 motion.\n'
                 "Blue x: where a non-moving object would be (the Gaia 2017.5 position).", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "alcor_c_2mass.png"), dpi=120)


if __name__ == "__main__":
    main()
    if os.path.exists(os.path.join(HERE, "..", "out", "alcor_c_2mass.json")):
        twomass_figure()
