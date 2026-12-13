#!/usr/bin/env python3
"""Fetch every Sentinel-2 view of Nikumaroro's north-west reef (public cloud-optimised files on AWS Open Data,
found through the Earth Search catalogue; no login). Reads only a 2.9 x 2.7 km window of four bands per scene
(near-infrared, red, blue at 10 m; scene classification at 20 m) and stores them in data/s2_stack.npz."""
import os, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, rasterio
from rasterio.windows import from_bounds, Window
from rasterio.warp import transform_bounds
from pystac_client import Client

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data")
BB = (-174.556, -4.672, -174.530, -4.648); SHAPE = (267, 290); BANDS = ("nir", "red", "blue", "scl")

def one(item):
    out = {}
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            for b in BANDS:
                with rasterio.open(item.assets[b].href) as ds:
                    w = from_bounds(*transform_bounds("EPSG:4326", ds.crs, *BB), transform=ds.transform); w = Window(round(w.col_off), round(w.row_off), SHAPE[1] // (2 if b == "scl" else 1), SHAPE[0] // (2 if b == "scl" else 1))
                    out[b] = ds.read(1, window=w)
        return item.id, out
    except Exception as e:
        return item.id, str(e)[:100]

def main():
    os.makedirs(D, exist_ok=True); p = os.path.join(D, "s2_stack.npz")
    if os.path.exists(p): print("already fetched"); return
    items = list(Client.open("https://earth-search.aws.element84.com/v1").search(collections=["sentinel-2-l2a"], bbox=[-174.56, -4.70, -174.48, -4.64], max_items=3000).items())
    items.sort(key=lambda i: i.datetime); t = time.time()
    with ThreadPoolExecutor(6) as ex: res = list(ex.map(one, items))
    good = [(i, r[1]) for i, r in zip(items, res) if isinstance(r[1], dict)]; print(len(items), "scenes,", len(good), "read,", round(time.time() - t), "s; failed:", [r for r in res if not isinstance(r[1], dict)][:3])
    np.savez_compressed(p, ids=np.array([i.id for i, _ in good]), when=np.array([i.datetime.strftime("%Y-%m-%d %H:%M:%S") for i, _ in good]), cloud=np.array([i.properties.get("eo:cloud_cover", np.nan) for i, _ in good]),
                        offset=np.array([bool(i.properties.get("earthsearch:boa_offset_applied", False)) for i, _ in good]), **{b: np.stack([r[b] for _, r in good]) for b in BANDS})

if __name__ == "__main__":
    main()
