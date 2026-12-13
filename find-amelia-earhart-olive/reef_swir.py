#!/usr/bin/env python3
"""A second look at the reef strip's flooding level, in a different part of the spectrum.

Shortwave infrared (Sentinel-2 band 11, 1.6 micrometres, 20 m pixels) is absorbed by millimetres of water: a
pixel is bright only while its surface is truly out of the water. The same hinge fit as reef.py, with the
attenuation rate left free up to very high values, gives the sea level at which each 20 m pixel goes dark.
It turns out the strip never brightens in this band (see the output), which is itself informative. Fetches band 11 for the same window; writes out/reef_swir.json"""
import os, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds, Window
from rasterio.warp import transform_bounds
from pystac_client import Client
import reef
from reef_fetch import BB, SHAPE

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")

def one(item):
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            with rasterio.open(item.assets["swir16"].href) as ds:
                w = from_bounds(*transform_bounds("EPSG:4326", ds.crs, *BB), transform=ds.transform); return ds.read(1, window=Window(round(w.col_off), round(w.row_off), SHAPE[1] // 2, SHAPE[0] // 2))
    except Exception as e:
        return None

def fetch():
    p = os.path.join(D, "s2_swir.npz")
    if not os.path.exists(p):
        items = list(Client.open("https://earth-search.aws.element84.com/v1").search(collections=["sentinel-2-l2a"], bbox=[-174.56, -4.70, -174.48, -4.64], max_items=3000).items()); items.sort(key=lambda i: i.datetime); t = time.time()
        with ThreadPoolExecutor(6) as ex: res = list(ex.map(one, items))
        ok = [r is not None for r in res]; print(sum(ok), "of", len(items), "read in", round(time.time() - t), "s")
        np.savez_compressed(p, when=np.array([i.datetime.strftime("%Y-%m-%d %H:%M:%S") for i, o in zip(items, ok) if o]), swir=np.stack([r for r in res if r is not None]))
    z = np.load(p); return pd.to_datetime(z["when"]), z["swir"].astype(np.float32)

def main():
    w2, swir = fetch(); when, tide, an, nir, red, blue = reef.load(); ok, sea = reef.clear_scenes(nir, red, blue); assert len(w2) == len(when) and (w2 == when).all()
    h = tide + np.where(np.isfinite(an), an, np.nanmean(an[ok])); R0, R1, C0, C1 = reef.R0 // 2, reef.R1 // 2, reef.C0 // 2, reef.C1 // 2
    sea2 = np.median(swir[:, 3:17, 3:30], axis=(1, 2)); y = swir[:, R0:R1, C0:C1] - sea2[:, None, None]; shp = y.shape[1:]; y = y.reshape(len(when), -1)
    wr, wc = reef.rowcol(*reef.WRECK); rr, cc = np.mgrid[R0:R1, C0:C1]; dn = (wr - (rr * 2 + 1)) * 10; de = ((cc * 2 + 1) - wc) * 10; strip = ((dn > 100) & (dn <= 700) & (de > 0) & (de <= 150)).ravel()
    reef.KG = (4.0, 8.0, 15.0, 30.0, 60.0); zb, kb, ab, r2, n = reef.fit(y[ok][:, strip], h[ok]); good = (r2 > 0.5) & (ab > 300) & (ab < 3500) & (zb > -0.79) & (zb < 0.59)
    bins = [(-0.9, -0.4), (-0.4, -0.2), (-0.2, 0.0), (0.0, 0.2), (0.2, 0.4), (0.4, 0.9)]; prof = [round(float(np.median(y[ok & (h >= a) & (h < b)][:, strip]))) for a, b in bins]
    nstrip = nir[:, reef.R0:reef.R1, reef.C0:reef.C1] - sea[:, None, None]; rr1, cc1 = np.mgrid[reef.R0:reef.R1, reef.C0:reef.C1]; s1 = ((wr - rr1) * 10 > 100) & ((wr - rr1) * 10 <= 700) & ((cc1 - wc) * 10 > 0) & ((cc1 - wc) * 10 <= 150)
    nprof = [round(float(np.median(nstrip[ok & (h >= a) & (h < b)][:, s1]))) for a, b in bins]
    out = dict(band="B11 (1610 nm), 20 m", clear_passes=int(ok.sum()), strip_pixels=int(strip.sum()), pixels_with_a_clean_hinge=int(good.sum()), sea_level_bins_m=bins,
               swir_brightness_above_open_sea_by_bin=prof, near_infrared_brightness_above_open_sea_by_bin=nprof, open_sea_swir_median=round(float(np.median(sea2[ok]))),
               reading="In shortwave infrared the strip is as dark as open water at every tide, low water included: its surface is wet (a film of water or wet algal turf) even when the near-infrared shows it at its brightest. So this band cannot time the flooding, and 'dry' in reef.py means no more than a film of water, not a dry surface.")
    print(out); json.dump(out, open(os.path.join(O, "reef_swir.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
