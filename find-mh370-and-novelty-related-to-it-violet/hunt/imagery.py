"""Public satellite imagery for 7-8 March 2014 from NASA GIBS (no account needed).

GIBS serves brightness-temperature layers as colour-mapped PNGs; the published colour map
(255 steps of about 0.63 K between 180 and 340 K) is inverted here to recover temperatures.

    python imagery.py fetch LAYER DATE LAT_S LAT_N LON_W LON_E [deg_per_pixel]

Tiles are cached in data/gibs/ (not committed).
"""
import io
import os
import re
import sys
import time
from pathlib import Path

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
import numpy as np
import requests
from PIL import Image

HERE = Path(__file__).resolve().parent
CACHE = HERE / "data" / "gibs"
WMS = "https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi"
CMAPS = {"VIIRS": "https://gibs.earthdata.nasa.gov/colormaps/v1.3/VIIRS_Brightness_Temp_BandI5.xml",
         "MODIS": "https://gibs.earthdata.nasa.gov/colormaps/v1.3/MODIS_Brightness_Temp_Band31.xml"}
TILE_DEG = 4.0
Image.MAX_IMAGE_PIXELS = None


def colormap(layer):
    key = "VIIRS" if layer.startswith("VIIRS") else "MODIS"
    f = CACHE / f"cmap_{key}.xml"
    if not f.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        f.write_bytes(requests.get(CMAPS[key], timeout=60).content)
    ent = re.findall(r'<ColorMapEntry rgb="([\d,]+)"[^>]*?value="[\(\[]([\d.]+),([\d.]+)[\)\]]"', f.read_text())
    lut = {}
    for rgb, lo, hi in ent:
        lut[tuple(int(x) for x in rgb.split(","))] = 0.5 * (float(lo) + float(hi))
    return lut


def tile(layer, date, lat_s, lon_w, res):
    d = CACHE / layer / date
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{lat_s:+06.1f}_{lon_w:+07.1f}_{res:.5f}.png"
    if not f.exists():
        n = int(round(TILE_DEG / res))
        params = {"SERVICE": "WMS", "VERSION": "1.1.1", "REQUEST": "GetMap", "LAYERS": layer, "STYLES": "",
                  "SRS": "EPSG:4326", "BBOX": f"{lon_w},{lat_s},{lon_w+TILE_DEG},{lat_s+TILE_DEG}",
                  "WIDTH": n, "HEIGHT": n, "FORMAT": "image/png", "TIME": date}
        for attempt in range(4):
            r = requests.get(WMS, params=params, timeout=180)
            if r.status_code == 200 and r.headers.get("content-type", "").startswith("image/png"):
                f.write_bytes(r.content)
                break
            time.sleep(5 * (attempt + 1))
        else:
            raise SystemExit(f"GIBS refused {layer} {date} {lat_s} {lon_w}: {r.status_code}")
        time.sleep(0.5)                                   # be gentle with the server
    return f


def load(layer, date, lat_s, lat_n, lon_w, lon_e, res=1 / 300.0, rgb=False):
    """Mosaic as an array [row 0 = north]. Brightness temperature in K (NaN where no data), or RGB."""
    lats = np.arange(np.floor(lat_s / TILE_DEG) * TILE_DEG, lat_n, TILE_DEG)
    lons = np.arange(np.floor(lon_w / TILE_DEG) * TILE_DEG, lon_e, TILE_DEG)
    n = int(round(TILE_DEG / res))
    lut = None if rgb else colormap(layer)
    rows = []
    for la in lats[::-1]:
        row = []
        for lo in lons:
            im = Image.open(tile(layer, date, float(la), float(lo), res)).convert("RGBA")
            a = np.asarray(im)
            if rgb:
                row.append(a[:, :, :3])
                continue
            key = (a[:, :, 0].astype(np.int32) << 16) | (a[:, :, 1].astype(np.int32) << 8) | a[:, :, 2]
            bt = np.full(key.shape, np.nan, dtype=np.float32)
            for (r, g, b), val in lut.items():
                bt[key == ((r << 16) | (g << 8) | b)] = val
            bt[a[:, :, 3] == 0] = np.nan
            row.append(bt)
        rows.append(np.concatenate(row, axis=1))
    img = np.concatenate(rows, axis=0)
    lat0, lon0 = lats[-1] + TILE_DEG, lons[0]
    i0, i1 = int(round((lat0 - lat_n) / res)), int(round((lat0 - lat_s) / res))
    j0, j1 = int(round((lon_w - lon0) / res)), int(round((lon_e - lon0) / res))
    return img[i0:i1, j0:j1], (lat_n, lon_w, res)


if __name__ == "__main__":
    if len(sys.argv) >= 8 and sys.argv[1] == "fetch":
        layer, date = sys.argv[2], sys.argv[3]
        lat_s, lat_n, lon_w, lon_e = (float(x) for x in sys.argv[4:8])
        res = float(sys.argv[8]) if len(sys.argv) > 8 else 1 / 300.0
        img, _ = load(layer, date, lat_s, lat_n, lon_w, lon_e, res)
        print(layer, date, img.shape, "valid fraction", float(np.isfinite(img).mean()),
              "BT range", float(np.nanmin(img)), float(np.nanmax(img)))
