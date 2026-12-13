#!/usr/bin/env python3
"""Check of the beach width (section 33, 10 m pixels) against sharper imagery.

Fetches 9 tiles of Esri World Imagery at zoom 17 (1.19 m per pixel at this latitude, the sharpest level served
here; the date of the image is not given by the tile service) covering the shore from the Norwich City wreck to 760 m north of it, into
data/esri/ (not kept in git). In each image row it finds the band of bright sand between the reef and the
ground behind (gaps of up to 7 m inside the band are counted as beach), and reports its width square to the shore, the width of the bare or bushy ground behind it up
to the first closed green canopy, and the bearing the beach faces.
Writes out/beach_hires.json"""
import os, io, json, math, time
import numpy as np, requests
from PIL import Image
from scipy.ndimage import uniform_filter

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data", "esri"); O = os.path.join(H, "out")
Z = 17; XS = range(1985, 1988); YS = range(67232, 67235); WRECK = (-4.6608, -174.5444)
URL = "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"

def mosaic():
    os.makedirs(D, exist_ok=True); m = np.zeros((256 * len(YS), 256 * len(XS), 3), np.float32)
    for i, x in enumerate(XS):
        for j, y in enumerate(YS):
            p = os.path.join(D, f"{Z}_{y}_{x}.jpg")
            if not os.path.exists(p):
                open(p, "wb").write(requests.get(URL.format(z=Z, y=y, x=x), headers={"User-Agent": "research-script/1.0"}, timeout=60).content); time.sleep(0.5)
            m[j * 256:(j + 1) * 256, i * 256:(i + 1) * 256] = np.asarray(Image.open(p).convert("RGB"))
    return m

def main():
    m = mosaic(); n = 2 ** Z; mpp = 40075016.686 * math.cos(math.radians(WRECK[0])) / n / 256
    wy = ((1 - math.asinh(math.tan(math.radians(WRECK[0]))) / math.pi) / 2 * n - YS[0]) * 256; wx = ((WRECK[1] + 180) / 360 * n - XS[0]) * 256
    r, g, b = m[..., 0], m[..., 1], m[..., 2]; bright = (r + g + b) / 3; sand = (bright > 158) & (np.abs(r - b) < 40) & (np.arange(m.shape[1])[None, :] > wx + 60); green = uniform_filter(((g > r + 12) & (g > b + 12) & (bright < 110)).astype(float), 9) > 0.6
    rows = []
    for y in range(max(int(wy - 760 / mpp), 5), int(wy - 100 / mpp), 4):
        s = uniform_filter(sand.astype(float), (5, 1))[y] > 0.5; xs = np.nonzero(s)[0]
        if len(xs) < 3: continue
        runs = np.split(xs, np.nonzero(np.diff(xs) > 6)[0] + 1); run = max(runs, key=len); x0, x1 = run[0], run[-1]; gx = np.nonzero(green[y, x1:])[0]
        rows.append((y, x0, x1, x1 + gx[0] if len(gx) else np.nan))
    a = np.array(rows, float); slope = np.gradient(uniform_filter(a[:, 1], 9), a[:, 0]); c = np.cos(np.arctan(slope)); width = (a[:, 2] - a[:, 1] + 1) * mpp * c; back = (a[:, 3] - a[:, 2]) * mpp * c; faces = (270 + np.degrees(np.arctan(-np.polyfit(a[:, 0], a[:, 1], 1)[0]))) % 360
    q = lambda v: [round(float(x), 1) for x in np.nanpercentile(v, [10, 50, 90])]
    out = dict(metres_per_pixel=round(mpp, 3), rows_measured=len(a), from_wreck_m=[round((wy - a[-1, 0]) * mpp), round((wy - a[0, 0]) * mpp)], sand_width_m_p10_50_90=q(width), share_of_rows_with_sand_under_15_m=round(float((width < 15).mean()), 2),
               back_of_sand_to_closed_canopy_m_p10_50_90=q(back), beach_faces_deg=round(float(faces), 1), sand_edge_from_wreck_east_m_p10_50_90=q((a[:, 1] - wx) * mpp))
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "beach_hires.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
