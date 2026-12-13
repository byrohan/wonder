#!/usr/bin/env python3
"""Is there any reef on Gardner that stays dry when the sea stands 0.3 m or more above its mean?

No fitting: for every reef pixel on the atoll (within 300 m of the open sea, bright at low water, not sand
or vegetation) the median near-infrared brightness in clear passes with the sea at +0.30 m or higher is
divided by its median brightness in clear passes with the sea below -0.25 m. Reef that floods goes dark;
ground that stays dry keeps its brightness. Pixels that keep 70% or more are mapped, with their distance
from the vegetation line and the size of the largest connected patches.
Needs atoll_fetch.py to have run (data/s2_atoll.npz). Writes out/high_ground.json"""
import os, json
import numpy as np, pandas as pd, pyproj
from scipy import ndimage
from gardner_tide import predictor

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")

def main():
    z = np.load(os.path.join(D, "s2_atoll.npz")); when = pd.to_datetime(z["when"]); nir = z["nir"].astype(np.float32); x0, y0 = [float(v) for v in z["origin"]]; S, R, C = nir.shape
    f, resid = predictor("ocean"); tide = f(when) / 1000.0; an = resid.reindex(when.floor("D")).values / 1000.0; h = tide + np.where(np.isfinite(an), an, np.nanmean(an))
    sea = np.median(nir[:, 350:700, 5:60], axis=(1, 2)); B = 50; nb_r, nb_c = R // (2 * B) + 1, C // (2 * B) + 1
    veg = np.median(nir[::6], axis=0) > 2800; ratio = np.full((S, nb_r, nb_c), np.nan, np.float32)          # clear sky per 1 km block, as in atoll.py
    for i in range(nb_r):
        for j in range(nb_c):
            m = veg[i * 2 * B:(i + 1) * 2 * B, j * 2 * B:(j + 1) * 2 * B]
            if m.sum() < 40: continue
            v = np.median(nir[:, i * 2 * B:(i + 1) * 2 * B, j * 2 * B:(j + 1) * 2 * B][:, m], axis=1); ratio[:, i, j] = v / np.median(v)
    hasveg = ~np.isnan(ratio[0]); idx = ndimage.distance_transform_edt(~hasveg, return_distances=False, return_indices=True); near = ratio[:, idx[0], idx[1]]; clear_blk = (near > 0.85) & (near < 1.2) & (sea < 600)[:, None, None]
    def med(sel):
        st = np.full((int(sel.sum()), R, C), np.nan, np.float32)
        for n_, s_ in enumerate(np.where(sel)[0]):
            m = np.kron(clear_blk[s_], np.ones((2 * B, 2 * B), bool))[:R, :C]; st[n_] = np.where(m & (nir[s_] < 6000), nir[s_] - sea[s_], np.nan)
        cnt = np.isfinite(st).sum(0); import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); mm = np.nanmedian(st, axis=0); sp = 1.4826 * np.nanmedian(np.abs(st - mm), axis=0) / np.where(mm > 0, mm, np.nan)
        return mm, cnt, sp
    lo, nlo, _ = med(h < -0.25); hi, nhi, cv = med(h >= 0.30); lo0 = np.nan_to_num(lo, nan=0.0)   # cv: pass-to-pass scatter at high sea level (surf flickers, dry ground does not)
    ocean = lo0 < 150; lab, n = ndimage.label(ocean); border = set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1]); border.discard(0); open_sea = np.isin(lab, list(border)); dist = ndimage.distance_transform_edt(~open_sea) * 10.0
    cand = (lo0 > 300) & (lo0 < 2600) & (dist <= 300) & (nlo >= 8) & (nhi >= 5) & ~veg; q = np.where(cand, hi / lo, np.nan); dveg = ndimage.distance_transform_edt(~veg) * 10.0
    out = dict(passes_low=int((h < -0.25).sum()), passes_high=int((h >= 0.30).sum()), reef_pixels=int(cand.sum()), share_of_low_water_brightness_kept_percentiles={p: round(float(np.nanpercentile(q, p)), 2) for p in (10, 25, 50, 75, 90, 95, 99)}, bands={})
    for a, b in ((0, 0.25), (0.25, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 9)):
        m = cand & (q >= a) & (q < b); out["bands"][f"{a}-{b}"] = dict(pixels=int(m.sum()), share=round(float(m.sum() / cand.sum()), 4), median_m_from_vegetation=round(float(np.median(dveg[m])), 0) if m.sum() else None, median_m_from_open_sea=round(float(np.median(dist[m])), 0) if m.sum() else None)
    for name, m in (("stays bright and steady (scatter under 0.2)", cand & (q >= 0.7) & (cv < 0.2)), ("stays bright and flickers (scatter 0.2 or more)", cand & (q >= 0.7) & ~(cv < 0.2))):
        out[name] = dict(pixels=int(m.sum()), share_of_reef=round(float(m.sum() / cand.sum()), 3), median_m_from_vegetation=round(float(np.median(dveg[m]))), median_m_from_open_sea=round(float(np.median(dist[m]))), share_within_30m_of_vegetation=round(float((dveg[m] <= 30).mean()), 2), share_more_than_60m_from_vegetation=round(float((dveg[m] > 60).mean()), 2), median_low_water_brightness=round(float(np.median(lo0[m]))))
    stay = cand & (q >= 0.7) & (cv < 0.2) & (dveg > 60); L, n = ndimage.label(stay, structure=np.ones((3, 3))); tr = pyproj.Transformer.from_crs(32701, 4326, always_xy=True); runs = []
    for k, sl in enumerate(ndimage.find_objects(L), 1):
        comp = np.argwhere(L[sl] == k)
        if len(comp) < 6: continue
        c0 = comp - comp.mean(0); w, v = np.linalg.eigh(np.cov(c0.T)); proj = c0 @ v[:, 1]; length = (proj.max() - proj.min() + 1) * 10; cy, cx = comp.mean(0) + (sl[0].start, sl[1].start); lon, lat = tr.transform(x0 + cx * 10 + 5, y0 - cy * 10 - 5)
        runs.append(dict(length_m=round(float(length)), mean_width_m=round(float(len(comp) * 100 / length)), pixels=int(len(comp)), lat=round(lat, 4), lon=round(lon, 4), median_m_from_vegetation=round(float(np.median(dveg[sl][L[sl] == k])))))
    runs.sort(key=lambda r: -r["length_m"]); out["steady_bright_pixels_more_than_60m_from_vegetation"] = int(stay.sum()); out["patches_300m_or_longer"] = int(sum(r["length_m"] >= 300 for r in runs)); out["longest_patches"] = runs[:6]
    for k, v in out.items(): print(k, v)
    json.dump(out, open(os.path.join(O, "high_ground.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
