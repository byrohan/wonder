"""Independent re-run of log result R52 (Olive, A7), written from its description only.

Claim: on Geoscience Australia's public Phase 2 sonar tile service, zooms 13 and
14, an 11 x 11 pixel window is fully transparent at contact FE0194 (92.771017 E,
34.681567 S) and inside the R38 strip (92.54170 E, 34.86735 S), and fully opaque at
contact FE0196 (92.791542 E, 34.760505 S).

Own tile arithmetic (standard Web-Mercator XYZ), own download, and two additions:
the opaque fraction of each whole tile (so "transparent" is not just a missing or
empty tile) and the distance from each point to the nearest opaque pixel in it.

    python checks/check_r52.py     # six small PNGs, prints and writes results/check_r52.json
"""
import io
import json
import math
import pathlib
import ssl
import time
import urllib.request

import numpy as np
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent.parent
DATA = HERE / "data" / "checks"
BASE = "https://mh370-tiles.ausseabed.gov.au/MH370_Phase2_5m_WGS84/"
POINTS = {"FE0194": (92.771017, -34.681567), "FE0196": (92.791542, -34.760505), "R38 strip": (92.54170, -34.86735)}


def tile_xy(lon, lat, z):
    n = 2 ** z
    phi = math.radians(lat)
    return (lon + 180.0) / 360.0 * n, (1.0 - math.log(math.tan(phi) + 1.0 / math.cos(phi)) / math.pi) / 2.0 * n


def get(name):
    DATA.mkdir(parents=True, exist_ok=True)
    out = DATA / name
    if not out.exists():
        try:
            import certifi
            ctx = ssl.create_default_context(cafile=certifi.where())
        except ImportError:
            ctx = ssl.create_default_context()
        time.sleep(1.5)
        req = urllib.request.Request(BASE + name, headers={"User-Agent": "wonder-mh370-check/1.0"})
        out.write_bytes(urllib.request.urlopen(req, timeout=60, context=ctx).read())
    return np.array(Image.open(io.BytesIO(out.read_bytes())).convert("RGBA"))


def main():
    rows = []
    for label, (lon, lat) in POINTS.items():
        for z in (13, 14):
            x, y = tile_xy(lon, lat, z)
            name = f"L{z}R{int(y)}C{int(x)}.png"
            img = get(name)
            h, w = img.shape[:2]
            i, j = int((x % 1) * w), int((y % 1) * h)
            win = img[max(j - 5, 0):j + 6, max(i - 5, 0):i + 6, 3]
            alpha = img[..., 3]
            jj, ii = np.nonzero(alpha > 0)
            m_per_px = 40075016.686 * math.cos(math.radians(lat)) / (2 ** z * w)
            near = float(np.hypot(ii - i, jj - j).min() * m_per_px) if len(ii) else None
            rows.append(dict(point=label, zoom=z, tile=name, size=[w, h], pixel=[i, j],
                             window_alpha_min=int(win.min()), window_alpha_max=int(win.max()),
                             tile_opaque_fraction=round(float((alpha > 0).mean()), 4),
                             nearest_opaque_pixel_m=None if near is None else round(near, 1),
                             metres_per_pixel=round(m_per_px, 2)))
            print(rows[-1])
    (HERE / "results" / "check_r52.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
