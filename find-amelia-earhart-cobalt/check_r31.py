#!/usr/bin/env python3
"""Own re-run of R31 (Sky): USS Ontario's bridge-log weather around the 1030 GMT call, from the Jacobson
database transcription (tighar.org WEATHER.PDF, explained in WXEXPLAN.PDF), and light ranges for the
logged visibility. Also compares the logged wind with the 20CRv3 10 m wind at the ship."""
import os, re, time, json
import numpy as np, requests, pymupdf
from scipy.optimize import brentq
import winds
from common import *

H = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(H, "data", "tighar"); os.makedirs(T, exist_ok=True)
p = os.path.join(T, "WEATHER.PDF")
if not os.path.exists(p):
    r = requests.get("https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF", headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content)
PTS = {"n": 0, "nexe": 56.25, "ne": 45, "ene": 67.5, "e": 90, "ese": 112.5, "sexe": 123.75, "se": 135, "sse": 157.5}
rows = []
for pg in pymupdf.open(p):
    for l in pg.get_text().splitlines():
        m = re.match(r"\s*ONTARIO 1937070(2)(\d{4})\s", l)
        if m and 800 <= int(m.group(2)) <= 1300:
            f = l.split(); i = [k for k, x in enumerate(f) if re.fullmatch(r"1937\d{8}", x)][1]     # index of local time
            if len(f) < i + 12: continue
            rows.append(dict(gmt=f[1][8:], lat=float(f[i+1]), lon=float(f[i+2]), wind=f[i+3], kt=int(f[i+4]), wx=f[i+9], cloud=" ".join(f[i+10:-5]), tenths=int(f[-4]), vis_nm=int(f[-3])))
U10 = winds.load("u10_mean") if os.path.exists(os.path.join(H, "data", "20cr_u10_mean.nc")) else None
V10 = winds.load("v10_mean") if U10 is not None else None
for r in rows:
    if U10 is not None:
        h = int(r["gmt"][:2]) + int(r["gmt"][2:]) / 60
        u = float(winds.sample(U10, [h], [r["lat"]], [r["lon"]], None)[0]) * MS_TO_KT; v = float(winds.sample(V10, [h], [r["lat"]], [r["lon"]], None)[0]) * MS_TO_KT
        d, s = wind_from(u, v); r["cr20_10m_from_deg"] = round(float(d), 1); r["cr20_10m_kt"] = round(float(s), 1); r["logged_from_deg"] = PTS.get(r["wind"])
    print(r)
def rng(I, V_m, E, h_ft=8000.0):
    s = 3.912 / V_m; slant = brentq(lambda x: I * np.exp(-s * x) / x**2 - E, 1.0, 5e6); h = h_ft * 0.3048
    return round(float(np.sqrt(max(slant**2 - h**2, 0)) / 1852), 2)
for V_m, lab in ((50000.0, "50 km"), (40 * 1852.0, "40 nm")):
    for I in (50, 500):
        print(lab, I, "cd: horizontal range from 8,000 ft", rng(I, V_m, 2e-6), "to", rng(I, V_m, 2e-7), "nm")
