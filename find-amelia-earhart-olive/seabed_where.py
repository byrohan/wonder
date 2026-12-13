#!/usr/bin/env python3
"""What the seabed is like in the three candidate areas of section 54, and inside the searched area.

Depth and slope from ETOPO 2022 (15 arc-second grid, NOAA), read through NOAA's public ERDDAP server.
Away from ship tracks ETOPO is predicted from satellite gravity and is smooth at scales under about
6 km, so slopes here are lower bounds and small seamounts are missing. The point is a first sorting:
how deep, and how much of each area is plain against seamount flank.

Writes out/seabed_where.json.
"""
import json
import os

import numpy as np
from netCDF4 import Dataset

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
D = os.path.join(H, "data", "etopo")
URL = ("https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_15s.nc"
       "?z%5B(-1.6):1:(3.6)%5D%5B(181.0):1:(185.2)%5D")
STEEP = 10.0          # degrees


def grid():
    p = os.path.join(D, "howland.nc")
    if not os.path.exists(p):
        import requests
        os.makedirs(D, exist_ok=True)
        r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=300)
        r.raise_for_status()
        open(p, "wb").write(r.content)
    ds = Dataset(p)
    lat = np.array(ds["latitude"][:], float)
    lon = np.array(ds["longitude"][:], float)
    z = np.array(ds["z"][:], float)
    if lat[0] > lat[-1]:
        lat, z = lat[::-1], z[::-1]
    return lat, lon, z


def main():
    lat, lon, z = grid()
    dy = (lat[1] - lat[0]) * 60 * 1852.0
    dx = (lon[1] - lon[0]) * 60 * 1852.0 * np.cos(np.radians(1.0))
    gy, gx = np.gradient(z, dy, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    LON, LAT = np.meshgrid(lon - 360.0, lat)
    x = (LON - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0]))
    y = (LAT - where.HOWLAND[0]) * where.NM_PER_DEG
    al, ac = where.to_line(x, y)
    cov, _ = where.chart_mask()
    ix = np.clip(np.floor((x - where.X_EDGES[0]) / where.CELL).astype(int), 0, cov.shape[1] - 1)
    iy = np.clip(np.floor((y - where.Y_EDGES[0]) / where.CELL).astype(int), 0, cov.shape[0] - 1)
    grey = cov[iy, ix] > 0.5
    out = dict(source="ETOPO 2022 15 arc-second", steep_means_slope_over_deg=STEEP, areas={})
    masks = {"the searched (grey) area": grey}
    for k, (a0, a1, c0, c1) in where.AREAS.items():
        masks[k] = (~grey) & (al >= a0) & (al < a1) & (ac >= c0) & (ac < c1)
    for k, m in masks.items():
        d = -z[m]
        s = slope[m]
        out["areas"][k] = dict(
            depth_m_p5_p50_p95=[int(v) for v in np.percentile(d, [5, 50, 95])], shallowest_m=int(d.min()), deepest_m=int(d.max()),
            share_shallower_than_4000m=round(float((d < 4000).mean()), 3),
            slope_deg_p50_p95=[round(float(v), 1) for v in np.percentile(s, [50, 95])],
            share_steeper_than_10deg=round(float((s > STEEP).mean()), 3),
            share_flatter_than_2deg=round(float((s < 2.0).mean()), 3))
        a = out["areas"][k]
        print("%-78s depth %s m (min %d) | above 4000 m %.0f%% | slope p50/p95 %s | steep %.1f%% | flat %.0f%%" % (
            k[:78], a["depth_m_p5_p50_p95"], a["shallowest_m"], 100 * a["share_shallower_than_4000m"], a["slope_deg_p50_p95"],
            100 * a["share_steeper_than_10deg"], 100 * a["share_flatter_than_2deg"]))
    json.dump(out, open(os.path.join(O, "seabed_where.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
