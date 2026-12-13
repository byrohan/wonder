#!/usr/bin/env python3
"""Own re-run of R50 (Sky): does the reanalysis' excess northward wind at Itasca (off Howland) persist
to the hours of the last calls? Splits the hourly bridge-log winds of 2 July at 1200 GMT and compares
with 20CRv3 at 10 m and at 1000 hPa (R50 used 1000 hPa). Needs check_r31.py and fetch_20cr.py to have run."""
import os, re
import numpy as np, pymupdf
import winds
from bridge_logs import DEG
from common import *

H = os.path.dirname(os.path.abspath(__file__)); HOW = PLACES["Howland"]; U10, V10 = winds.load("u10_mean"), winds.load("v10_mean")
rows = []
for pg in pymupdf.open(os.path.join(H, "data", "tighar", "WEATHER.PDF")):
    for l in pg.get_text().splitlines():
        m = re.match(r"\s*(ONTARIO|ITASCA)\s+(19370702\d{4})\s", l)
        if not m: continue
        f = l.split(); ii = [k for k, x in enumerate(f) if re.fullmatch(r"1937\d{8}", x)]
        if len(ii) < 2 or len(f) < ii[1] + 12 or f[ii[1]+3] not in DEG: continue
        i = ii[1]; h = int(f[1][8:10]) + int(f[1][10:12]) / 60; lat, lon = float(f[i+1]), float(f[i+2])
        if lat == 0 and lon == 0: lat, lon = HOW[0], HOW[1] % 360
        if h > 20.6: continue
        logged_n = -int(f[i+4]) * np.cos(np.radians(DEG[f[i+3]]))
        v10 = float(winds.sample(V10, [h], [lat], [lon], None)[0]) * MS_TO_KT; v1000 = float(winds.sample(winds.V, [h], [lat], [lon], [1000.0])[0]) * MS_TO_KT
        rows.append((m.group(1), h, logged_n, v10, v1000))
for ship in ("ITASCA", "ONTARIO"):
    for name, sel in (("0000-1159 GMT", lambda h: h < 12), ("1200-2030 GMT", lambda h: h >= 12)):
        r = [x for x in rows if x[0] == ship and sel(x[1])]
        ln, a, b = np.mean([x[2] for x in r]), np.mean([x[3] for x in r]), np.mean([x[4] for x in r])
        print(f"{ship} {name}: {len(r)} entries; logged north component {ln:+.2f} kt; 20CRv3 10 m {a:+.2f} (model minus log {a-ln:+.2f}); 1000 hPa {b:+.2f} (model minus log {b-ln:+.2f})")
