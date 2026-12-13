#!/usr/bin/env python3
"""How high is Nikumaroro's north-west reef flat? A satellite measurement, using the tide as the ruler.

Water absorbs near-infrared light within a few decimetres, so a reef pixel is bright in near-infrared while it is
exposed (or holds only a film of water) and darkens as the sea covers it. Sentinel-2 passed over the island 304
times in 2022-2026, always at 2207 GMT, at tides from -0.80 to +0.49 m. For each 10 m pixel this fits

    brightness = A * exp(-k * max(0, h - z))        h = sea level at the pass (m), z = the pixel's flooding level

and reports z: the sea level above which the pixel starts to be covered. h is the Gardner tide hindcast
(gardner_tide.py) plus, where the Kanton gauge was working, that day's non-tidal sea level there. Heights are
about the 1972-2026 mean sea level of the Kanton record.

Needs reef_fetch.py to have run. Writes out/reef.json, out/reef_z.npy and out/reef.png"""
import os, json
import numpy as np, pandas as pd, pyproj
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from gardner_tide import predictor

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
X0, Y0 = 771140.1, 9485776.2                                  # UTM zone 1S corner of the window, 10 m pixels
WRECK = (-4.6608, -174.5444)                                  # SS Norwich City, approximate
R0, R1, C0, C1 = 40, 262, 95, 180                             # analysis box (rows, columns): the western reef
ZG = np.arange(-0.80, 0.61, 0.02); KG = (4.0, 6.0, 8.0, 10.0)

def rowcol(lat, lon):
    x, y = pyproj.Transformer.from_crs(4326, 32701, always_xy=True).transform(lon, lat); return (Y0 - y) / 10, (x - X0) / 10

def load():
    z = np.load(os.path.join(D, "s2_stack.npz")); when = pd.to_datetime(z["when"]); f, resid = predictor("ocean")
    tide = f(when) / 1000.0; an = resid.reindex(when.floor("D")).values / 1000.0
    nir = z["nir"].astype(np.float32); red = z["red"].astype(np.float32); blue = z["blue"].astype(np.float32)
    return when, tide, an, nir, red, blue

def clear_scenes(nir, red, blue):
    """Keep scenes where the island's vegetation next to the reef looks like vegetation (no cloud, no cloud shadow)."""
    veg = (slice(130, 200), slice(166, 190)); n = np.median(nir[:, veg[0], veg[1]], axis=(1, 2)); r = np.median(red[:, veg[0], veg[1]], axis=(1, 2)); b = np.median(blue[:, veg[0], veg[1]], axis=(1, 2))
    ndvi = (n - r) / (n + r + 1); ref = np.median(n[ndvi > 0.6]); ok = (ndvi > 0.6) & (n > 0.8 * ref) & (n < 1.25 * ref) & (b < 1200)
    sea = np.median(nir[:, 5:35, 5:60], axis=(1, 2)); ok &= sea < 600                      # open water in the corner must be dark (no cloud, little glint)
    return ok, sea

def fit(y, h):
    """y: scenes x pixels (sea-corrected brightness), h: scenes. Grid search on z and k, A by least squares; one pass of outlier trimming."""
    best = np.full(y.shape[1], np.inf); zb = np.zeros(y.shape[1]); kb = np.zeros(y.shape[1]); ab = np.zeros(y.shape[1]); w = np.isfinite(y).astype(np.float32); y0 = np.nan_to_num(y)
    for it in range(2):
        best[:] = np.inf
        for k in KG:
            for z in ZG:
                g = np.exp(-k * np.clip(h - z, 0, None)).astype(np.float32)[:, None]; a = (w * y0 * g).sum(0) / np.maximum((w * g * g).sum(0), 1e-6); sse = (w * (y0 - a * g) ** 2).sum(0)
                m = sse < best; best[m] = sse[m]; zb[m] = z; kb[m] = k; ab[m] = a[m]
        if it == 0:
            g = np.exp(-kb[None, :] * np.clip(h[:, None] - zb[None, :], 0, None)); res = y0 - ab * g; mad = np.nanmedian(np.abs(np.where(w > 0, res, np.nan)), axis=0) + 1
            w = w * (np.abs(res) < 4 * mad)
    n = w.sum(0); const = (w * (y0 - (w * y0).sum(0) / np.maximum(n, 1)) ** 2).sum(0); r2 = 1 - best / np.maximum(const, 1e-6)
    return zb, kb, ab, r2, n

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); out = dict(scenes=int(len(when)), clear=int(ok.sum()), clear_with_gauge=int((ok & np.isfinite(an)).sum()))
    y = nir[:, R0:R1, C0:C1] - sea[:, None, None]; y[blue[:, R0:R1, C0:C1] > 2500] = np.nan; shp = y.shape[1:]; y = y.reshape(len(when), -1)
    res = {}
    for name, sel, h in (("tide_plus_gauge", ok & np.isfinite(an), tide + np.nan_to_num(an)), ("tide_only", ok, tide + float(np.nanmean(an[ok])))):
        zb, kb, ab, r2, n = fit(y[sel], h[sel]); res[name] = [a.reshape(shp) for a in (zb, kb, ab, r2, n)]
        out[name] = dict(scenes=int(sel.sum()), sea_level_range_m=[round(float(h[sel].min()), 2), round(float(h[sel].max()), 2)])
    out["mean_gauge_anomaly_m"] = round(float(np.nanmean(an[ok])), 3)
    zb, kb, ab, r2, n = res["tide_plus_gauge"]; z2 = res["tide_only"][0]; r22 = res["tide_only"][3]
    flat = (r2 > 0.5) & (ab > 300) & (ab < 2500) & (zb > ZG[0] + 0.01) & (zb < ZG[-1] - 0.01)            # pixels whose brightness really follows the sea level
    wr, wc = rowcol(*WRECK); rr, cc = np.mgrid[R0:R1, C0:C1]; dist_n = (wr - rr) * 10; dist_e = (cc - wc) * 10
    def stats(mask, label):
        v = zb[mask & flat]; v2 = z2[mask & flat & (r22 > 0.5)]
        d = dict(pixels=int(mask.sum()), fitted=int(v.size), z_median_m=round(float(np.median(v)), 2) if v.size else None, z_p10_p90_m=[round(float(x), 2) for x in np.percentile(v, [10, 90])] if v.size else None,
                 z_median_tide_only_m=round(float(np.median(v2)), 2) if v2.size else None, k_median=round(float(np.median(kb[mask & flat])), 1) if v.size else None); out[label] = d; print(label, d)
    stats(np.ones(shp, bool), "whole_western_reef")
    stats((dist_n > 100) & (dist_n <= 700) & (dist_e > 0) & (dist_e <= 150), "strip_100_700m_north_of_wreck_within_150m_of_its_longitude")
    for a, b in ((0, 50), (50, 100), (100, 150), (150, 200), (200, 300)): stats((dist_n > 100) & (dist_n <= 700) & (dist_e > a) & (dist_e <= b), f"north_strip_{a}_{b}m_inshore_of_wreck_longitude")
    stats((dist_n > -600) & (dist_n <= -100) & (dist_e > 0) & (dist_e <= 150), "strip_100_600m_south_of_wreck")
    np.save(os.path.join(O, "reef_z.npy"), np.where(flat, zb, np.nan).astype(np.float32)); json.dump(out, open(os.path.join(O, "reef.json"), "w"), indent=1)
    best = int(np.argmin(np.where(ok, tide, 9))); fig, ax = plt.subplots(1, 3, figsize=(16, 7.5))
    ax[0].imshow(np.clip(nir[best, R0:R1, C0:C1] / 3000, 0, 1), cmap="gray"); ax[0].set_title(f"near-infrared at the lowest clear tide ({tide[best]:+.2f} m, {str(when[best])[:10]})", fontsize=8)
    hi = int(np.argmax(np.where(ok, tide, -9))); ax[1].imshow(np.clip(nir[hi, R0:R1, C0:C1] / 3000, 0, 1), cmap="gray"); ax[1].set_title(f"near-infrared at the highest clear tide ({tide[hi]:+.2f} m, {str(when[hi])[:10]})", fontsize=8)
    im = ax[2].imshow(np.where(flat, zb, np.nan), cmap="viridis", vmin=-0.6, vmax=0.5); ax[2].set_title("flooding level z of each reef pixel (m about mean sea level)", fontsize=8); plt.colorbar(im, ax=ax[2], fraction=0.04)
    for a in ax: a.plot(wc - C0, wr - R0, "r+", ms=12); a.set_xticks([]); a.set_yticks([])
    plt.tight_layout(); plt.savefig(os.path.join(O, "reef.png"), dpi=110)

if __name__ == "__main__":
    main()
