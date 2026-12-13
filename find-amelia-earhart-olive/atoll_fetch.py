#!/usr/bin/env python3
"""As reef_fetch.py, for the whole of Nikumaroro: near-infrared (10 m) and scene classification (20 m) for an
8.0 x 7.3 km window of every Sentinel-2 pass. Stores data/s2_atoll.npz (about 150 MB, not in git)."""
import os, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, rasterio
from rasterio.windows import from_bounds, Window
from rasterio.warp import transform_bounds
from pystac_client import Client

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data")
BB = (-174.556, -4.712, -174.484, -4.646); SHAPE = (730, 800)

def one(item):
    try:
        out = {}
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            for b, f in (("nir", 1), ("scl", 2)):
                with rasterio.open(item.assets[b].href) as ds:
                    w = from_bounds(*transform_bounds("EPSG:4326", ds.crs, *BB), transform=ds.transform); w = Window(round(w.col_off / 1) , round(w.row_off), SHAPE[1] // f, SHAPE[0] // f)
                    out[b] = ds.read(1, window=w)
                    if b == "nir": out["origin"] = (ds.transform.c + w.col_off * 10, ds.transform.f - w.row_off * 10)
        return out
    except Exception as e:
        return str(e)[:100]

def main():
    os.makedirs(D, exist_ok=True); p = os.path.join(D, "s2_atoll.npz")
    if os.path.exists(p): print("already fetched"); return
    items = list(Client.open("https://earth-search.aws.element84.com/v1").search(collections=["sentinel-2-l2a"], bbox=[-174.56, -4.70, -174.48, -4.64], max_items=3000).items()); items.sort(key=lambda i: i.datetime); t = time.time()
    with ThreadPoolExecutor(6) as ex: res = list(ex.map(one, items))
    good = [(i, r) for i, r in zip(items, res) if isinstance(r, dict)]; print(len(items), "passes,", len(good), "read,", round(time.time() - t), "s", [r for r in res if not isinstance(r, dict)][:2])
    np.savez_compressed(p, when=np.array([i.datetime.strftime("%Y-%m-%d %H:%M:%S") for i, _ in good]), origin=np.array(good[0][1]["origin"]), nir=np.stack([r["nir"] for _, r in good]), scl=np.stack([r["scl"] for _, r in good]))

if __name__ == "__main__":
    main()
