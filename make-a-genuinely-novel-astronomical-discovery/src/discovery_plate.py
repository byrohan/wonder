"""Discovery plate: one shareable figure of the Alcor companion.

A  where it is: the Pan-STARRS1 z-band image as a negative, with a Big Dipper locator
B  what it likely looks like: an illustration whose colour is computed from the visible-light Gaia
   spectra of known L2 dwarfs and whose size comes from the BHAC15 models (cloud bands are assumed)
C  its light: Gaia DR4 RP spectrum against the best-matching L2 template
D  its motion: east-west position in five ground-based surveys, 1999-2023, against Gaia's track
E  its mass: BHAC15 cooling tracks with the measured temperature at the Ursa Major group's age
F  the system: projected distances from Alcor on a logarithmic scale

Everything drawn in panels A and C-F is measured data or a published model; only panel B is an illustration.
Output: figures/alcor_c_discovery_plate.png
"""
import os, sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Circle
from scipy import ndimage
from astropy.wcs import WCS, FITSFixedWarning
from astropy.visualization import ZScaleInterval, ImageNormalize, AsinhStretch

warnings.simplefilter("ignore", FITSFixedWarning)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)
from xp_spectrum import templates, fetch_many, calibrated, fit, WAVE, TARGET, LIGHT
from characterise_alcor_c import read_bhac
from plot_alcor_images import predict, ALCOR, load
import uhs_alcor_c as U

INK, MUTED, RULE, ACCENT = "#111111", "#666666", "#cfcfcf", "#c8321e"
RJUP_RSUN, MJUP_PER_MSUN = 71492.0 / 695700.0, 1047.57
plt.rcParams.update({"font.family": ["Avenir Next", "Helvetica Neue", "DejaVu Sans"], "font.size": 9.5, "axes.linewidth": 0.7,
                     "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 3, "ytick.major.size": 3})
HALO = [pe.withStroke(linewidth=2.8, foreground="white")]


# ---------------------------------------------------------------------------------------------- colour seen by eye
def cmf(lam):
    """CIE 1931 colour-matching functions, analytic fit of Wyman, Sloan & Shirley (2013)."""
    g = lambda mu, s1, s2: np.exp(-0.5 * ((lam - mu) / np.where(lam < mu, s1, s2)) ** 2)
    return (1.056 * g(599.8, 37.9, 31.0) + 0.362 * g(442.0, 16.0, 26.7) - 0.065 * g(501.1, 20.4, 26.2),
            0.821 * g(568.8, 46.9, 40.5) + 0.286 * g(530.9, 16.3, 31.1),
            1.217 * g(437.0, 11.8, 36.0) + 0.681 * g(459.0, 26.0, 13.8))


def linear_rgb(lam, flux):
    x, y, z = cmf(lam); X, Y, Z = (np.trapezoid(flux * c, lam) for c in (x, y, z))
    rgb = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]]) @ np.array([X, Y, Z])
    rgb = rgb - min(rgb.min(), 0.0)                                  # out of gamut: add white until no channel is negative
    return rgb / rgb.max()


def srgb(c):
    c = np.clip(c, 0, 1); return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def eye_colour(tab, tpl, cut=590.0):
    """Colour to the eye from the stacked 400-750 nm Gaia spectra of the L1.5-L2.5 templates.

    Blueward of `cut` the stacked spectra carry little flux (550-580 nm: 8 +- 1 % of the 725 nm level, against
    21 % for a 2011 K blackbody), and Gaia's BP spectra of sources this faint and red show wiggles of that size
    (a bump near 500 nm appears in the M dwarfs too). Only light redward of the sodium D lines is therefore used.
    Using every wavelength instead would give orange, linear RGB (1, 0.34, 0.04), rather than red.
    """
    import gaiaxpy
    lam = np.arange(400.0, 751.0, 2.0)
    ids = set(tpl[tpl.spt.between(11.5, 12.5)].source_id.astype("int64"))
    df = tab.to_pandas(); df = df[df.source_id.isin(ids)].reset_index(drop=True)
    for c in df.columns:
        if isinstance(df[c].iloc[0], (list, np.ndarray)): df[c] = df[c].apply(lambda v: np.asarray(v, dtype=float))
    for band in ("bp", "rp"):
        if f"{band}_coefficient_correlations" not in df:
            df[f"{band}_coefficient_correlations"] = df[f"{band}_coefficients"].apply(lambda v: np.zeros(len(v) * (len(v) - 1) // 2))
    out, _ = gaiaxpy.calibrate(df, sampling=lam, save_file=False, release="dr4", truncation=False, disable_info=True)
    stack = np.array([np.asarray(f, float) / np.nanmean(np.asarray(f, float)[(lam > 700) & (lam < 750)]) for f in out.flux])
    med = np.nanmedian(stack, axis=0); err = 1.4826 * np.nanmedian(np.abs(stack - med), axis=0) / np.sqrt(len(stack))
    yellow = (lam >= 550) & (lam <= 580)
    h, c, k = 6.626e-34, 2.998e8, 1.381e-23; l = lam * 1e-9
    bb = 1.0 / (l ** 5 * (np.exp(h * c / (l * k * 2011.0)) - 1)); bb /= bb[(lam > 700) & (lam < 750)].mean()
    info = dict(n=len(stack), yellow=float(med[yellow].mean()), yellow_err=float(err[yellow].mean()), yellow_blackbody=float(bb[yellow].mean()))
    return linear_rgb(lam, np.where(lam >= cut, np.clip(med, 0, None), 0.0)), linear_rgb(lam, bb), info


# ---------------------------------------------------------------------------------------------- panel B: illustration
def portrait(base, W=1500, H=1140, seed=11):
    rng = np.random.default_rng(seed)
    cx, cy, R = 0.335 * W, 0.47 * H, 0.275 * H
    yy, xx = np.mgrid[0:H, 0:W].astype(float)
    x, y = (xx - cx) / R, (cy - yy) / R
    rr = np.hypot(x, y); z = np.sqrt(np.clip(1 - rr ** 2, 0, 1))
    pa, inc = np.deg2rad(13.0), np.deg2rad(24.0)                    # assumed spin-axis tilt; nothing is known about it
    x1, y1 = x * np.cos(pa) + y * np.sin(pa), -x * np.sin(pa) + y * np.cos(pa)
    y2, z2 = y1 * np.cos(inc) - z * np.sin(inc), y1 * np.sin(inc) + z * np.cos(inc)
    lat, lon = np.arcsin(np.clip(y2, -1, 1)), np.arctan2(x1, z2)

    def streaks(nlat, nlon, slat, slon):
        t = ndimage.gaussian_filter(rng.standard_normal((nlat, nlon)), (slat, slon), mode=("nearest", "wrap")); return t / t.std()

    def sample(tex):
        u = (lat / np.pi + 0.5) * (tex.shape[0] - 1); v = (lon / (2 * np.pi) + 0.5) * tex.shape[1]
        return ndimage.map_coordinates(tex, [u, v], order=1, mode="wrap")

    warp = 0.045 * sample(streaks(70, 280, 3.0, 12.0))
    bands = sum(a * np.sin(n * (lat + warp) + ph) for a, n, ph in ((0.50, 7, 0.4), (0.30, 13, 1.9), (0.20, 22, 4.0)))
    tex = 0.6 * sample(streaks(100, 400, 1.4, 16.0)) + 0.4 * sample(streaks(220, 880, 1.1, 9.0))
    limb = 1 - 0.58 * (1 - z) - 0.10 * (1 - z) ** 2
    I = np.clip(limb * (1 + 0.13 * bands + 0.09 * tex), 0, None)
    hot = np.clip(I / 0.75, 0, None)                                 # hotter gaps between clouds slightly more orange, the limb redder
    g = base[1] + 0.10 * np.clip(hot - 0.85, 0, None)
    disc = np.stack([I, g * I * hot ** 0.9, base[2] * I * hot ** 1.5], -1)
    d = np.clip(rr - 1, 0, None)
    glow = (0.085 * np.exp(-d / 0.03) + 0.028 * np.exp(-d / 0.20))[..., None] * np.array([1.0, base[1] * 0.5, base[2] * 0.3])
    edge = np.clip((1 - rr) * R + 0.5, 0, 1)[..., None]              # one-pixel anti-aliased limb
    return srgb(disc * edge + glow * (1 - edge)), (cx, cy, R)


# ---------------------------------------------------------------------------------------------- helpers
def heading(fig, x, y, letter, title, sub):
    fig.text(x, y, letter, fontsize=10.5, fontweight="bold", color="white", ha="center", va="center", bbox=dict(boxstyle="square,pad=0.28", fc=INK, ec=INK))
    t = fig.text(x + 0.0135, y, title, fontsize=10.5, fontweight="bold", va="center")
    x1 = t.get_window_extent(fig.canvas.get_renderer()).x1 / fig.bbox.width
    fig.text(x1 + 0.007, y, sub, fontsize=9.3, color=MUTED, va="center")


def clean(ax, keep=("left", "bottom")):
    for s in ("top", "right", "left", "bottom"): ax.spines[s].set_visible(s in keep)
    ax.tick_params(labelsize=8.5, length=3)


def tangent(ra, dec, ra0=186.0, dec0=55.6):
    a, d, a0, d0 = map(np.deg2rad, (ra, dec, ra0, dec0)); den = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return -np.degrees(np.cos(d) * np.sin(a - a0) / den), np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / den)


# ---------------------------------------------------------------------------------------------- the plate
def main():
    # ---- data ------------------------------------------------------------------------------------------------------
    tpl = templates()
    target_row = fetch_many([TARGET], D("data", "alcor", "xp", "alcor_c_xp_continuous.parquet"))
    tab = fetch_many(tpl.source_id.tolist(), D("data", "alcor", "xp", "template_rows_light.parquet"), columns=LIGHT)
    tspec, _ = calibrated(target_row); spec, _ = calibrated(tab); tf, te = tspec[TARGET]
    rows = []
    for r in tpl[tpl.source_id.isin(spec)].itertuples():
        f, e = spec[r.source_id]; sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
        if np.isfinite(sn) and sn >= 15: rows.append(dict(name=r.name, spt_opt=r.spt_opt, source_id=int(r.source_id), chi2=fit(tf, te, f, False)[0]))
    best = pd.DataFrame(rows).sort_values("chi2").iloc[0]
    base, bb, info = eye_colour(tab, tpl)
    print("best template:", best["name"], best.spt_opt, round(best.chi2), "| eye colour (linear RGB):", base.round(3), "sRGB", (srgb(base) * 255).round().astype(int),
          "| 2011 K blackbody:", bb.round(3), "|", {k: round(v, 4) if isinstance(v, float) else v for k, v in info.items()})
    iso = read_bhac(D("data", "ref", "bhac15", "BHAC15_iso.2mass.txt"), 3)
    a4 = iso[0.4]; rad = float(np.interp(0.055, a4[:, 0], a4[:, 4])) / RJUP_RSUN
    print("model radius at 0.4 Gyr, 0.055 Msun: %.2f Jupiter radii" % rad)

    fig = plt.figure(figsize=(16, 10), dpi=240, facecolor="white")
    # ---- header ----------------------------------------------------------------------------------------------------
    fig.text(0.035, 0.951, "A brown dwarf beside Alcor", fontsize=31, fontweight="bold", va="center")
    fig.text(0.036, 0.911, "A faint companion to the naked-eye star in the handle of the Big Dipper, 80 light-years away, found in Gaia DR4 data.",
             fontsize=12.5, color=MUTED, va="center")
    fig.text(0.9625, 0.953, "DISCOVERY CLAIM  ·  NOT YET PEER REVIEWED", fontsize=9.5, fontweight="bold", ha="right", va="center",
             bbox=dict(boxstyle="square,pad=0.5", fc="white", ec=INK, lw=0.9))
    fig.text(0.965, 0.911, "Gaia DR4 1565090038328509696  ·  provisional name Alcor C  ·  11 December 2026", fontsize=9.5, color=MUTED, ha="right", va="center")
    fig.add_artist(plt.Line2D([0.035, 0.965], [0.888, 0.888], color=INK, lw=0.9))

    # ---- A: sky image ----------------------------------------------------------------------------------------------
    heading(fig, 0.0415, 0.866, "A", "WHERE IT IS", "Pan-STARRS1 telescope image, 2011, as a negative; masked pixels filled in")
    axA = fig.add_axes([0.035, 0.1796, 0.419, 0.6704])
    data, hd = load("ps1_z.fits"); wcs = WCS(hd); ep = 2011.3; s = 0.25
    xa, ya = wcs.all_world2pix(*predict(ep, **ALCOR), 0); xc, yc = wcs.all_world2pix(*predict(ep), 0)
    x0, x1, y0, y1 = int(xa - 200), int(xa + 200), int(ya - 150), int(ya + 250)
    sub = data[y0:y1, x0:x1].copy()
    ext = ((x0 - xa) * s, (x1 - xa) * s, (y0 - ya) * s, (y1 - ya) * s)
    uu, vv = np.meshgrid(np.linspace(ext[0], ext[1], sub.shape[1]), np.linspace(ext[2], ext[3], sub.shape[0]))
    bad = ~np.isfinite(sub); core = bad & (np.hypot(uu, vv) < 15)
    norm = ImageNormalize(sub[~bad], interval=ZScaleInterval(contrast=0.15), stretch=AsinhStretch(0.3))
    sub[core] = np.nanmax(sub)                                                             # saturated core: beyond the display range
    rest = bad & ~core                                                                     # other masked pixels: filled from their surroundings
    if rest.any():
        idx = ndimage.distance_transform_edt(rest, return_distances=False, return_indices=True)
        filled = np.where(rest, sub[tuple(idx)], sub); sub[rest] = ndimage.gaussian_filter(filled, 5)[rest]
    axA.imshow(sub, origin="lower", cmap="gray_r", norm=norm, extent=ext, interpolation="bicubic")
    axA.set_xlim(ext[0], ext[1]); axA.set_ylim(ext[2], ext[3]); axA.set_xticks([]); axA.set_yticks([])
    uc, vc = (xc - xa) * s, (yc - ya) * s
    axA.add_patch(Circle((uc, vc), 3.6, fill=False, ec=ACCENT, lw=2.2))
    axA.plot([uc + 2.9, uc + 10.5], [vc + 2.3, vc + 9.0], color=INK, lw=0.9)
    axA.text(uc + 11.5, vc + 13.0, "Alcor C", fontsize=14, fontweight="bold", va="center", path_effects=HALO)
    axA.text(uc + 11.5, vc + 9.4, "brown dwarf, type L2", fontsize=9.5, va="center", path_effects=HALO)
    axA.text(uc + 11.5, vc + 6.6, "a million times fainter than Alcor", fontsize=9.5, va="center", path_effects=HALO)
    axA.text(-46.5, -12.5, "Alcor", fontsize=14, fontweight="bold", va="center", path_effects=HALO)
    axA.text(-46.5, -16.1, "visible to the naked eye;", fontsize=9.5, va="center", path_effects=HALO)
    axA.text(-46.5, -18.9, "its glare fills the centre", fontsize=9.5, va="center", path_effects=HALO)
    axA.plot([-36.5, -17.0], [-12.5, -7.5], color=INK, lw=0.9, path_effects=HALO)
    ud = 30.0                                                                              # dimension line
    for v_, u_ in ((0.0, 21.0), (vc, uc + 5.0)): axA.plot([u_, ud + 2.5], [v_, v_], color=INK, lw=0.7, ls=(0, (2, 2)), path_effects=HALO)
    axA.plot([ud, ud], [0, vc], color=INK, lw=1.3, path_effects=HALO)
    for v_ in (0.0, vc): axA.plot([ud - 1.4, ud + 1.4], [v_, v_], color=INK, lw=1.3, path_effects=HALO)
    axA.text(ud + 2.6, vc / 2 + 1.7, "33 arcseconds", fontsize=10.5, fontweight="bold", va="center", path_effects=HALO)
    axA.text(ud + 2.6, vc / 2 - 1.7, "807 au", fontsize=10.5, fontweight="bold", va="center", path_effects=HALO)
    ub, vb = ext[0] + 5.5, ext[2] + 6.0                                                    # scale bar
    axA.plot([ub, ub + 10], [vb, vb], color=INK, lw=2.4, solid_capstyle="butt", path_effects=HALO)
    axA.text(ub, vb + 2.2, "10 arcseconds = 246 au", fontsize=9, path_effects=HALO)
    ra_a, dec_a = predict(ep, **ALCOR)                                                     # compass from the image's own WCS
    xn, yn = wcs.all_world2pix(ra_a, dec_a + 10 / 3600, 0); xe, ye = wcs.all_world2pix(ra_a + 10 / 3600 / np.cos(np.deg2rad(dec_a)), dec_a, 0)
    cu, cv = ext[1] - 7.5, ext[2] + 6.0
    for (dx, dy), lab in ((((xn - xa) / 40 * 7.5, (yn - ya) / 40 * 7.5), "N"), (((xe - xa) / 40 * 7.5, (ye - ya) / 40 * 7.5), "E")):
        axA.annotate("", xy=(cu + dx, cv + dy), xytext=(cu, cv), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.1, mutation_scale=9))
        axA.text(cu + dx * 1.32, cv + dy * 1.32, lab, fontsize=9, fontweight="bold", ha="center", va="center", path_effects=HALO)
    # locator
    axL = fig.add_axes([0.0415, 0.7026, 0.158, 0.138]); axL.set_facecolor("white")
    stars = dict(Dubhe=(165.9320, 61.7510, 1.79), Merak=(165.4603, 56.3824, 2.37), Phecda=(178.4577, 53.6948, 2.44), Megrez=(183.8565, 57.0326, 3.32),
                 Alioth=(193.5073, 55.9598, 1.77), Mizar=(200.9814, 54.9254, 2.04), Alkaid=(206.8852, 49.3133, 1.86))
    P = {k: tangent(v[0], v[1]) for k, v in stars.items()}
    for chain in (("Dubhe", "Merak", "Phecda", "Megrez", "Dubhe"), ("Megrez", "Alioth", "Mizar", "Alkaid")):
        axL.plot([P[k][0] for k in chain], [P[k][1] for k in chain], color=MUTED, lw=0.8, zorder=1)
    for k, v in stars.items(): axL.scatter(*P[k], s=46 * 10 ** (-0.3 * (v[2] - 1.8)), color=INK, zorder=2, lw=0)
    axL.scatter(*tangent(201.3064, 54.9880), s=7, color=INK, zorder=2, lw=0)
    axL.add_patch(Circle(P["Mizar"], 1.25, fill=False, ec=ACCENT, lw=1.5, zorder=3))
    axL.text(P["Mizar"][0] + 0.2, P["Mizar"][1] + 2.1, "Mizar + Alcor", fontsize=8.5, fontweight="bold", ha="center", va="bottom")
    axL.text(0.035, 0.07, "THE BIG DIPPER", transform=axL.transAxes, fontsize=7.5, color=MUTED, fontweight="bold")
    axL.set_xlim(-14.5, 14.0); axL.set_ylim(-8.0, 9.2); axL.set_aspect("equal", adjustable="box"); axL.set_xticks([]); axL.set_yticks([])
    for sp in axL.spines.values(): sp.set_linewidth(0.8)

    # ---- B: illustration -------------------------------------------------------------------------------------------
    heading(fig, 0.4865, 0.866, "B", "WHAT IT LIKELY LOOKS LIKE", "illustration, not a photograph")
    axB = fig.add_axes([0.48, 0.4895, 0.30, 0.3605])
    img, (cx, cy, R) = portrait(base); Hh, Ww = img.shape[:2]
    axB.imshow(img, extent=(0, Ww, Hh, 0), interpolation="lanczos"); axB.set_xlim(0, Ww); axB.set_ylim(Hh, 0); axB.axis("off")
    rj = R / rad; jx = 0.775 * Ww
    axB.add_patch(Circle((jx, cy), rj, fc="#161616", ec="#bdbdbd", lw=1.0))
    axB.add_patch(Circle((48 - rj / RJUP_RSUN, cy), rj / RJUP_RSUN, fill=False, ec="#bdbdbd", lw=1.0))
    lab = dict(ha="center", va="center")
    axB.text(cx, cy + R + 95, "Alcor C", fontweight="bold", fontsize=10.5, color="#f2f2f2", **lab)
    axB.text(cx, cy + R + 150, "glowing at about 2,000 K", fontsize=8.6, color="#c4c4c4", **lab)
    axB.text(jx, cy + R + 95, "Jupiter, same scale", fontweight="bold", fontsize=10.5, color="#f2f2f2", **lab)
    axB.text(jx, cy + R + 150, "similar size, about 1/60 of the mass", fontsize=8.6, color="#c4c4c4", **lab)
    axB.text(70, 62, "the Sun's edge,", color="#c4c4c4", fontsize=8.6, va="center"); axB.text(70, 112, "same scale", color="#c4c4c4", fontsize=8.6, va="center")
    for i, line in enumerate(("Colour from the visible-light spectra of %d known L2 dwarfs: nearly all the light Gaia records" % info["n"],
                              "from them is deep red. Size from models (%.2f times Jupiter's radius)." % rad,
                              "Cloud bands are assumed: no telescope has resolved its surface.")):
        fig.text(0.48, 0.474 - 0.0142 * i, line, fontsize=8.5, color=MUTED, va="center")

    # ---- key numbers -----------------------------------------------------------------------------------------------
    tiles = (("80 light-years", "from Earth (24.6 parsecs, measured by parallax)"),
             ("L2 ± 1", "spectral type, from Gaia's spectrum"),
             ("2,011 ± 87 K", "surface temperature (the Sun: 5,772 K)"),
             ("51–66 Jupiters", "mass, from models at age 414 million years"),
             ("807 au", "from Alcor (27 × the Sun–Neptune distance)"))
    y = 0.832
    for big, small in tiles:
        fig.text(0.802, y, big, fontsize=19, fontweight="bold", va="center")
        fig.text(0.802, y - 0.0275, small, fontsize=8.8, color=MUTED, va="center")
        y -= 0.0705
        if big != tiles[-1][0]: fig.add_artist(plt.Line2D([0.802, 0.965], [y + 0.0265, y + 0.0265], color=RULE, lw=0.7))

    # ---- C: spectrum -----------------------------------------------------------------------------------------------
    heading(fig, 0.4865, 0.412, "C", "ITS LIGHT", "Gaia spectrum")
    axC = fig.add_axes([0.495, 0.2096, 0.128, 0.178]); clean(axC)
    n = np.nanmedian(tf[(WAVE > 880) & (WAVE < 940)]); f, e = spec[int(best.source_id)]; chi2, coef, model, m = fit(tf, te, f, False)
    sc = coef[0] * np.nanmedian(np.abs(tf[m])) / np.nanmedian(np.abs(f[m]))
    axC.fill_between(WAVE, (tf - te) / n, (tf + te) / n, color="#dddddd", lw=0)
    axC.plot(WAVE, f * sc / n, color=INK, lw=1.0); axC.plot(WAVE, tf / n, color=ACCENT, lw=2.0)
    axC.set_xlim(690, 1010); axC.set_ylim(0, 1.72); axC.set_xticks([700, 800, 900, 1000]); axC.set_yticks([0, 0.5, 1.0, 1.5])
    axC.set_xlabel("wavelength (nanometres)", fontsize=8.5); axC.set_ylabel("brightness", fontsize=8.5)
    axC.plot([700, 722], [1.60, 1.60], color=ACCENT, lw=2.0); axC.text(728, 1.60, "Alcor C", fontsize=8.5, va="center")
    axC.plot([700, 722], [1.42, 1.42], color=INK, lw=1.0); axC.text(728, 1.42, "a known L2 dwarf", fontsize=8.5, va="center")
    for wl, tx, ty, t, ha in ((768, 742, 0.62, "potassium", "center"), (868, 905, 0.17, "metal hydrides", "center")):
        y_at = np.interp(wl, WAVE, tf / n); up = ty > y_at
        axC.plot([wl, wl], [y_at + (0.07 if up else -0.07), ty - 0.07 if up else ty + 0.10], color=MUTED, lw=0.7)
        axC.text(wl if up else tx, ty, t, fontsize=7.8, color=MUTED, ha=ha, va="center")

    # ---- D: motion -------------------------------------------------------------------------------------------------
    heading(fig, 0.6615, 0.412, "D", "ITS MOTION", "1999–2023")
    axD = fig.add_axes([0.670, 0.2096, 0.128, 0.178]); clean(axD)
    Pg = U.ground_positions(); G = U.GAIA; tt = np.linspace(1998, 2025, 50)
    axD.plot(tt, 119.0 * (tt - G["epoch"]) / 1000, color=MUTED, lw=1.0, ls=(0, (4, 2)))
    axD.plot(tt, G["pmra"] * (tt - G["epoch"]) / 1000, color=INK, lw=1.0)
    mk = {"2MASS image (this work)": "v", "2MASS pipeline Ks": "v", "SDSS": "s", "Pan-STARRS1": "o", "UKIRT (J, K, H)": "D"}
    for sname, g in Pg.groupby("survey", sort=False):
        axD.scatter(g.epoch, g.dx / 1000, s=30 if sname.startswith("UKIRT") else 17, marker=mk[sname], color=ACCENT, lw=0.5, edgecolor="white", zorder=3)
    for (tx, ty, t, ha) in ((2000.8, -2.52, "2MASS", "left"), (2002.5, -1.27, "SDSS", "center"), (2012.2, -1.25, "Pan-STARRS1", "left"), (2022.4, 0.88, "UKIRT", "right")):
        axD.text(tx, ty, t, fontsize=7.8, color=MUTED, ha=ha, va="center")
    axD.text(1998.7, 0.88, "solid: Gaia's track", fontsize=7.8, color=MUTED, va="center"); axD.text(1998.7, 0.56, "dashed: Alcor's own drift", fontsize=7.8, color=MUTED, va="center")
    axD.set_xlim(1998, 2025); axD.set_ylim(-2.8, 1.1); axD.set_xticks([2000, 2010, 2020]); axD.set_yticks([-2, -1, 0, 1])
    axD.set_xlabel("year", fontsize=8.5); axD.set_ylabel("shift east (arcseconds)", fontsize=8.5)

    # ---- E: mass ---------------------------------------------------------------------------------------------------
    heading(fig, 0.8365, 0.412, "E", "ITS MASS", "cooling models")
    axE = fig.add_axes([0.845, 0.2096, 0.120, 0.178]); clean(axE)
    ages = sorted(a for a in iso if 0.2 <= a <= 5)
    for mass in (0.04, 0.05, 0.06, 0.072, 0.09):
        pts = [(a, float(iso[a][np.isclose(iso[a][:, 0], mass), 1][0])) for a in ages if np.isclose(iso[a][:, 0], mass).any()]
        xs, ys = zip(*pts); limit = mass == 0.072
        axE.plot(xs, ys, color=INK if limit else "#9a9a9a", lw=1.5 if limit else 0.9, ls=(0, (4, 2)) if limit else "-")
        axE.text(0.185, ys[0], "%d" % round(mass * MJUP_PER_MSUN), fontsize=7.8, color=INK if limit else MUTED, ha="right", va="center", fontweight="bold" if limit else "normal")
    axE.errorbar([0.414], [2011], yerr=[87], xerr=[0.023], color=ACCENT, lw=1.4, capsize=0, zorder=4)
    axE.scatter([0.414], [2011], s=46, color=ACCENT, edgecolor="white", lw=0.8, zorder=5)
    axE.text(0.475, 2011, "Alcor C", fontsize=8.2, fontweight="bold", va="center", path_effects=HALO, zorder=6)
    axE.text(5.0, 2720, "stars stay hot", fontsize=7.8, color=MUTED, ha="right", va="center")
    axE.text(5.0, 1600, "brown dwarfs", fontsize=7.8, color=MUTED, ha="right", va="center"); axE.text(5.0, 1500, "keep cooling", fontsize=7.8, color=MUTED, ha="right", va="center")
    axE.text(0.125, 3010, "mass in Jupiters; dashed: lightest star", fontsize=7.6, color=MUTED, va="center")
    axE.set_xscale("log"); axE.set_xlim(0.12, 5.3); axE.set_ylim(1430, 2950); axE.set_xticks([0.2, 0.5, 1, 2, 5]); axE.set_xticklabels(["0.2", "0.5", "1", "2", "5"])
    axE.set_xticks([], minor=True); axE.set_yticks([1500, 2000, 2500])
    axE.set_xlabel("age (billion years)", fontsize=8.5); axE.set_ylabel("temperature (K)", fontsize=8.5)

    # ---- F: the system ---------------------------------------------------------------------------------------------
    heading(fig, 0.0415, 0.1335, "F", "THE SYSTEM", "seven objects; distance from Alcor on the sky in astronomical units (1 au = Earth to Sun), logarithmic scale")
    axF = fig.add_axes([0.035, 0.064, 0.93, 0.05]); clean(axF, keep=("bottom",))
    axF.set_xscale("log"); axF.set_xlim(4.2, 42000); axF.set_ylim(0, 1); axF.set_yticks([])
    axF.set_xticks([10, 100, 1000, 10000]); axF.set_xticklabels(["10 au", "100 au", "1,000 au", "10,000 au"]); axF.set_xticks([], minor=True); axF.spines["bottom"].set_bounds(8.5, 42000)
    axF.scatter([5.2], [0.55], s=250, marker="*", color=INK, lw=0, clip_on=False); axF.text(6.3, 0.55, "Alcor", fontsize=9.5, fontweight="bold", va="center")
    axF.scatter([27.3], [0.55], s=40, color=INK, lw=0); axF.text(31.5, 0.55, "Alcor B  ·  red dwarf  ·  27 au  ·  found 2009", fontsize=9, va="center")
    axF.plot([30.07, 30.07], [0, 0.22], color=MUTED, lw=0.8); axF.text(32.5, 0.12, "Neptune's orbit", fontsize=7.8, color=MUTED, va="center")
    axF.scatter([807], [0.55], s=95, color=ACCENT, lw=0); axF.text(940, 0.55, "Alcor C  ·  brown dwarf  ·  807 au", fontsize=9.5, fontweight="bold", va="center")
    for dx_ in (0.86, 0.94, 1.07, 1.17): axF.scatter([17390 * dx_], [0.55], s=52, color=INK, lw=0)
    axF.text(17390 * 0.80, 0.55, "Mizar  ·  four stars  ·  17,400 au", fontsize=9, va="center", ha="right")

    # ---- footer ----------------------------------------------------------------------------------------------------
    fig.text(0.035, 0.016, "Data: ESA Gaia DR4, Pan-STARRS1, 2MASS, SDSS, UKIRT Hemisphere Survey, UltracoolSheet.  Models: Baraffe et al. 2015.  "
             "The mass comes from models and the bound orbit is inferred statistically; neither has been measured directly.  Code: github.com/byrohan/wonder",
             fontsize=8, color=MUTED, va="center")
    os.makedirs(D("figures"), exist_ok=True)
    fig.savefig(D("figures", "alcor_c_discovery_plate.png"), dpi=240, facecolor="white")
    print("saved")


if __name__ == "__main__":
    main()
