#!/usr/bin/env python3
"""The same fit-free reef check for McKean Island, Gardner's nearest neighbour (about 69 nm to the north-east).

McKean is the other Phoenix island near the 157-337 line. Does its reef flat stay dry any longer than
Gardner's? Near-infrared (10 m) for a 3.8 x 3.4 km window of every Sentinel-2 pass is fetched from the public
Earth Search archive (cached in data/s2_mckean.npz, not in git). Sea level is the Gardner tide prediction of
gardner_tide.py; the two islands are close enough for the ocean tide to differ by minutes and centimetres,
which is not checked here. Reef pixels are those bright at low water (sea below -0.25 m) that are not land
(land: bright at all sea levels in the median). For each, brightness with the sea at +0.30 m or more over
brightness at low water. Writes out/mckean.json"""
import os, json, time, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds, Window
from rasterio.warp import transform_bounds
from scipy import ndimage
from pystac_client import Client
from gardner_tide import predictor

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
BB = (-174.140, -3.610, -174.106, -3.580); SHAPE = (340, 380)

def one(item):
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            with rasterio.open(item.assets["nir"].href) as ds:
                w = from_bounds(*transform_bounds("EPSG:4326", ds.crs, *BB), transform=ds.transform); w = Window(round(w.col_off), round(w.row_off), SHAPE[1], SHAPE[0]); a = ds.read(1, window=w, boundless=True, fill_value=0)
        return a
    except Exception as e:
        return str(e)[:100]

def fetch():
    os.makedirs(D, exist_ok=True); p = os.path.join(D, "s2_mckean.npz")
    if not os.path.exists(p):
        items = list(Client.open("https://earth-search.aws.element84.com/v1").search(collections=["sentinel-2-l2a"], bbox=[-174.13, -3.60, -174.115, -3.59], max_items=3000).items()); items.sort(key=lambda i: i.datetime); t = time.time()
        with ThreadPoolExecutor(6) as ex: res = list(ex.map(one, items))
        good = [(i, r) for i, r in zip(items, res) if not isinstance(r, str)]; print(len(items), "passes,", len(good), "read,", round(time.time() - t), "s")
        np.savez_compressed(p, when=np.array([i.datetime.strftime("%Y-%m-%d %H:%M:%S") for i, _ in good]), nir=np.stack([r for _, r in good]))
    z = np.load(p); return pd.to_datetime(z["when"]), z["nir"].astype(np.float32)

def main():
    when, nir = fetch(); f, _ = predictor("ocean"); h = np.asarray(f(when)) / 1000.0 + 0.095      # 0.095 m: mean sea level of the satellite years above the tide-gauge record mean (out/reef.json), as used for the Gardner strip
    full = (nir > 0).mean(axis=(1, 2)) > 0.999; sea = np.median(nir[:, 5:60, 5:60], axis=(1, 2)); med = np.median(nir[full][::4], axis=0); land = med > 2200; core = ndimage.binary_erosion(land, iterations=3)
    lv = np.array([np.median(x[core]) for x in nir]); ref = np.median(lv[full & (sea < 600)]); ok = full & (sea < 600) & (lv > 0.8 * ref) & (lv < 1.25 * ref)
    _, idx = np.unique(np.array([str(w)[:10] for w in when]), return_index=True); keep = np.zeros(len(when), bool); keep[idx] = True; ok &= keep
    A = nir - sea[:, None, None]; lo = ok & (h < -0.25); hi = ok & (h >= 0.30)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); L = np.median(A[lo], axis=0); Hh = np.median(A[hi], axis=0); cv = 1.4826 * np.median(np.abs(A[hi] - Hh), axis=0) / np.maximum(Hh, 1)
    shore = ndimage.binary_dilation(land, iterations=2); reef = (L > 300) & ~shore; q = Hh / np.maximum(L, 1); dl = ndimage.distance_transform_edt(~land) * 10
    out = dict(passes=int(len(when)), clear_passes=int(ok.sum()), passes_low=int(lo.sum()), passes_high=int(hi.sum()), land_pixels=int(land.sum()), land_area_km2=round(float(land.sum()) / 1e4, 2), reef_pixels=int(reef.sum()), reef_area_km2=round(float(reef.sum()) / 1e4, 2), median_low_water_brightness=round(float(np.median(L[reef]))),
               share_of_low_water_brightness_kept_percentiles={p: round(float(np.percentile(q[reef], p)), 2) for p in (10, 25, 50, 75, 90)}, bands={})
    for a, b in ((0, 0.25), (0.25, 0.5), (0.5, 0.7), (0.7, 9)):
        m = reef & (q >= a) & (q < b); out["bands"][f"{a}-{b}"] = dict(share=round(float(m.sum() / reef.sum()), 3), median_m_from_land=round(float(np.median(dl[m]))) if m.sum() else None)
    for nm, m in (("stays bright and steady (scatter under 0.2)", reef & (q >= 0.7) & (cv < 0.2)), ("stays bright and flickers: surf", reef & (q >= 0.7) & ~(cv < 0.2))):
        out[nm] = dict(share_of_reef=round(float(m.sum() / reef.sum()), 3), median_m_from_land=round(float(np.median(dl[m]))) if m.sum() else None)
    out["reef_width_m_median_distance_of_outer_reef_pixels_from_land"] = round(float(np.percentile(dl[reef], 90)))
    st = reef & (q >= 0.7) & (cv < 0.2); out["steady_bright_reef_pixels"] = int(st.sum()); out["steady_bright_more_than_40m_from_land"] = int((st & (dl > 40)).sum())
    # the fitted flooding level of section 5, pixel by pixel, to tell high reef from surf
    from reef import fit, ZG
    y = A[ok][:, reef]; zb, kb, ab, r2, n = fit(y, h[ok]); good = (r2 > 0.5) & (ab > 300) & (ab < 2500) & (zb > ZG[0] + 0.01) & (zb < ZG[-1] - 0.01); d = dl[reef]; qq = q[reef]
    out["fitted_flooding_level"] = dict(grid_m=[round(float(ZG[0]), 2), round(float(ZG[-1]), 2)], reef_pixels_fitted=int(good.sum()), share_fitted=round(float(good.mean()), 2), z_median_m=round(float(np.median(zb[good])), 2), z_p10_p90_m=[round(float(x), 2) for x in np.percentile(zb[good], [10, 90])], z_max_m=round(float(zb[good].max()), 2),
                                        share_flooding_above_0p2m=round(float((zb[good] > 0.2).mean()), 3), share_flooding_above_0p3m=round(float((zb[good] > 0.3).mean()), 3),
                                        inner_reef_within_60m_of_land=dict(fitted=int((good & (d <= 60)).sum()), z_median_m=round(float(np.median(zb[good & (d <= 60)])), 2)), outer_reef=dict(fitted=int((good & (d > 60)).sum()), z_median_m=round(float(np.median(zb[good & (d > 60)])), 2)),
                                        of_pixels_keeping_70pct=dict(pixels=int((qq >= 0.7).sum()), fitted=int((good & (qq >= 0.7)).sum()), z_median_m=round(float(np.median(zb[good & (qq >= 0.7)])), 2) if (good & (qq >= 0.7)).sum() else None))
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "mckean.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
