#!/usr/bin/env python3
"""The reef flooding level of reef.py, for the whole ocean-side reef of Nikumaroro, and the question it answers:
at the sea level of a given moment, how much of the reef flat was dry, and how long was the longest dry stretch?

Needs atoll_fetch.py to have run. Passes are judged clear from the island's own vegetation (the scene classification mistakes
bright reef for cloud); each reef pixel within 300 m of the open ocean gets a flooding level z as in reef.py.
Writes out/atoll.json, out/atoll_z.npy, out/atoll.png"""
import os, json
import numpy as np, pandas as pd, pyproj
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import reef
from gardner_tide import predictor

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
LEVELS = {"low water 1750 GMT 2 July (-0.44 m)": -0.44, "mean sea level": 0.0, "2230 GMT, with 1937 sea-level trend (+0.16 m)": 0.16, "2230 GMT, no sea-level change (+0.29 m)": 0.29, "high water 0000 GMT (+0.41 m)": 0.41}

def main():
    z = np.load(os.path.join(D, "s2_atoll.npz")); when = pd.to_datetime(z["when"]); nir = z["nir"].astype(np.float32); scl = z["scl"]; x0, y0 = [float(v) for v in z["origin"]]; S, R, C = nir.shape
    f, resid = predictor("ocean"); tide = f(when) / 1000.0; an = resid.reindex(when.floor("D")).values / 1000.0; h = tide + np.where(np.isfinite(an), an, np.nanmean(an))
    sea = np.median(nir[:, 350:700, 5:60], axis=(1, 2)); B = 50; nb_r, nb_c = R // (2 * B) + 1, C // (2 * B) + 1
    # The scene classification calls bright reef and surf "cloud", so clear sky is judged from the island's vegetation instead:
    # in each 1 km block the vegetation's near-infrared brightness must be within 15% below / 20% above its usual value
    # (cloud brightens it, cloud shadow darkens it), in the block itself and in every vegetated block around it.
    veg = np.median(nir[::6], axis=0) > 2800; ratio = np.full((S, nb_r, nb_c), np.nan, np.float32)
    for i in range(nb_r):
        for j in range(nb_c):
            m = veg[i * 2 * B:(i + 1) * 2 * B, j * 2 * B:(j + 1) * 2 * B]
            if m.sum() < 40: continue
            v = np.median(nir[:, i * 2 * B:(i + 1) * 2 * B, j * 2 * B:(j + 1) * 2 * B][:, m], axis=1); ratio[:, i, j] = v / np.median(v)
    # each block takes the verdict of the nearest vegetated block (itself, if it has vegetation)
    hasveg = ~np.isnan(ratio[0]); idx = ndimage.distance_transform_edt(~hasveg, return_distances=False, return_indices=True); near = ratio[:, idx[0], idx[1]]
    clear_blk = (near > 0.85) & (near < 1.2) & (sea < 600)[:, None, None]
    print("clear passes per 1 km block:"); print(clear_blk.sum(0))
    lo = h < -0.25; stack = np.full((int(lo.sum()), R, C), np.nan, np.float32)
    for n_, s_ in enumerate(np.where(lo)[0]):
        m = np.kron(clear_blk[s_], np.ones((2 * B, 2 * B), bool))[:R, :C]; stack[n_] = np.where(m & (nir[s_] < 6000), nir[s_] - sea[s_], np.nan)
    cnt = np.isfinite(stack).sum(0); med_low = np.nan_to_num(np.nanmedian(stack, axis=0), nan=0.0); del stack                    # median brightness at low water
    ocean = med_low < 150; lab, n = ndimage.label(ocean); border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1]); border.discard(0)
    open_sea = np.isin(lab, list(border)); dist = ndimage.distance_transform_edt(~open_sea) * 10.0
    cand = (med_low > 300) & (med_low < 2600) & (dist <= 300) & (cnt >= 8); rr, cc = np.where(cand); print("passes", S, "| reef pixels within 300 m of open sea:", int(cand.sum()))
    zmap = np.full((R, C), np.nan, np.float32); r2map = np.full((R, C), np.nan, np.float32); reef.KG = (3.0, 4.0, 6.0)
    for bi in range(nb_r):
        for bj in range(nb_c):
            sel = (rr // (2 * B) == bi) & (cc // (2 * B) == bj); ok = clear_blk[:, bi, bj]
            if sel.sum() == 0 or ok.sum() < 30: continue
            y = nir[ok][:, rr[sel], cc[sel]] - sea[ok][:, None]; y[y > 2600] = np.nan; zb, kb, ab, r2, nn = reef.fit(y, h[ok])
            good = (r2 > 0.5) & (ab > 300) & (zb > reef.ZG[0] + 0.01) & (zb < reef.ZG[-1] - 0.01); zmap[rr[sel], cc[sel]] = np.where(good, zb, np.nan); r2map[rr[sel], cc[sel]] = r2
    fitted = np.isfinite(zmap); tr = pyproj.Transformer.from_crs(32701, 4326, always_xy=True)
    out = dict(passes=int(S), reef_pixels_within_300m_of_open_sea=int(cand.sum()), fitted=int(fitted.sum()), z_percentiles_m={p: round(float(np.nanpercentile(zmap, p)), 2) for p in (5, 25, 50, 75, 90, 95, 99)}, levels={})
    for name, lv in LEVELS.items():
        dry = fitted & (zmap > lv); L, n = ndimage.label(dry, structure=np.ones((3, 3))); runs = []
        for sl_i, sl in enumerate(ndimage.find_objects(L), 1):
            comp = np.argwhere(L[sl] == sl_i)
            if len(comp) < 4: continue
            c0 = comp - comp.mean(0); ev, evec = np.linalg.eigh(np.cov(c0.T)); proj = c0 @ evec[:, 1]; length = float(proj.max() - proj.min() + 1) * 10; width = float(len(comp) * 100 / max(length, 10))
            cy, cx = comp.mean(0) + (sl[0].start, sl[1].start); lon, lat = tr.transform(x0 + cx * 10 + 5, y0 - cy * 10 - 5); runs.append(dict(length_m=round(length), mean_width_m=round(width), pixels=int(len(comp)), lat=round(lat, 4), lon=round(lon, 4)))
        runs.sort(key=lambda r: -r["length_m"])
        out["levels"][name] = dict(sea_level_m=lv, share_of_fitted_reef_dry=round(float(dry.sum() / fitted.sum()), 3), dry_stretches_300m_or_longer=int(sum(r["length_m"] >= 300 for r in runs)), dry_stretches_500m_or_longer=int(sum(r["length_m"] >= 500 for r in runs)), longest=runs[:4])
        print(name, {k: v for k, v in out["levels"][name].items() if k != "longest"}, runs[:3])
    np.save(os.path.join(O, "atoll_z.npy"), zmap); json.dump(out, open(os.path.join(O, "atoll.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 2, figsize=(16, 7.5)); ax[0].imshow(np.clip(med_low / 3000, 0, 1), cmap="gray"); ax[0].set_title("near-infrared, median of clear low-water passes", fontsize=9)
    im = ax[1].imshow(zmap, cmap="viridis", vmin=-0.6, vmax=0.4); ax[1].set_title("flooding level of ocean-side reef pixels (m about mean sea level)", fontsize=9); plt.colorbar(im, ax=ax[1], fraction=0.035)
    for a in ax: a.set_xticks([]); a.set_yticks([])
    plt.tight_layout(); plt.savefig(os.path.join(O, "atoll.png"), dpi=100)

if __name__ == "__main__":
    main()
