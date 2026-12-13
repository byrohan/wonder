#!/usr/bin/env python3
"""Could she have seen a ship at all at 1030 GMT, and from how far?

1. Sky at both candidate ships at 1030 GMT 2 July 1937 (Sun, Moon altitude): was it dark?
2. What the ships' own logbooks (ICOADS) say about cloud and visibility that day within 450 nm of the ships.
3. Allard's law: range at which a light of a given intensity reaches the eye's threshold, for the
   logged visibility. Intensities are labelled assumptions, not records.
Run fetch_icoads.py first (and celestial.py once, which downloads de421.bsp). Writes out/visibility.json"""
import os, json
import numpy as np, pandas as pd
from scipy.optimize import brentq
from skyfield.api import Loader, wgs84
from common import *

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
SHIPS = {"ontario": ONTARIO, "steamer": (-1.67, 167.28)}
out = {}

load = Loader(os.path.join(H, "data")); ts = load.timescale(); eph = load("de421.bsp")
t = ts.utc(1937, 7, 2, 10, 30); sky = {}
for k, (la, lo) in SHIPS.items():
    obs = eph["earth"] + wgs84.latlon(la, lo)
    sky[k] = {b: round(float(obs.at(t).observe(eph[b]).apparent().altaz()[0].degrees), 1) for b in ("sun", "moon")}
    sky[k]["local_mean_time_h"] = round((10.5 + lo / 15) % 24, 2)
out["sky_at_1030_gmt"] = sky; print(sky)

d = pd.read_csv(os.path.join(O, "icoads_1937_box.csv"), dtype={"ID": str})
d = d[(d.MO == 7) & (((d.DY == 1) & (d.HR >= 12)) | (d.DY == 2) | ((d.DY == 3) & (d.HR <= 0)))].copy()
d["nm_ontario"] = gc_dist(d.LAT.values, d.LON360.values, *ONTARIO); d["nm_steamer"] = gc_dist(d.LAT.values, d.LON360.values, *SHIPS["steamer"])
near = d[(d.nm_ontario < 450) | (d.nm_steamer < 450)].sort_values(["DY", "HR"])
cols = ["DY", "HR", "LAT", "LON360", "ID", "DCK", "D", "W", "N", "NH", "VV", "WW", "nm_ontario", "nm_steamer"]
print(near[cols].round(1).to_string(index=False))
near[cols].round(2).to_csv(os.path.join(O, "cloud_near_ships.csv"), index=False)
out["logbook_reports_within_450nm_12Z_1Jul_to_00Z_3Jul"] = dict(n=int(len(near)), ships=int(near.ID.nunique()),
    cloud_oktas=[None if np.isnan(x) else int(x) for x in near.N], median_cloud_oktas=float(near.N.median()),
    visibility_codes=[None if np.isnan(x) else int(x) for x in near.VV],
    note="VV 97 = 10-20 km, 98 = 20-50 km, 99 = 50 km or more (WMO code 4377)")

def allard_range_nm(I_cd, vis_km, E_lux):
    s = 3.912 / (vis_km * 1000.0)
    return brentq(lambda x: I_cd * np.exp(-s * x) / x**2 - E_lux, 1.0, 5e6) / 1852.0
LIGHTS = {"steamer masthead oil/electric light, about 50 cd (the 1910 rule: visible 5 miles)": 50,
          "working deck lights, about 500 cd (assumed)": 500,
          "a 5,000 cd fixed light, the figure Nauru radioed for its new light (from secondary sources)": 5000,
          "a 1,000,000 cd searchlight pointed at the aircraft (no record that either ship did this)": 1e6}
tab = {}
for name, I in LIGHTS.items():
    tab[name] = {f"vis {v} km, threshold {E:.0e} lux": round(allard_range_nm(I, v, E), 1) for v in (20, 50) for E in (2e-7, 2e-6)}
    print(name, tab[name])
out["light_range_nm_allard"] = tab
out["thresholds"] = "2e-7 lux = the standard practical threshold for a point light on a dark night; 2e-6 lux = ten times that, for an unalerted pilot looking through a windscreen"
lat = json.load(open(os.path.join(O, "lateral.json")))
out["passes"] = [{k: v for k, v in r.items() if k == "scenario" or k.startswith("closest_pass") or k.startswith("share_passing")} for r in lat]
json.dump(out, open(os.path.join(O, "visibility.json"), "w"), indent=1)
