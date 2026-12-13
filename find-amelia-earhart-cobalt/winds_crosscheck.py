#!/usr/bin/env python3
"""Does the wind result survive a change of reanalysis?  Repeats the along-route calculation of winds.py
with the older 20th Century Reanalysis version 2 (2-degree grid, 6-hourly, different forecast model,
observation archive and sea-surface temperatures) and prints both side by side.
Run fetch_20cr.py, fetch_20cr_v2.py and winds.py first.  Writes out/winds_crosscheck.json"""
import os, json
import numpy as np, xarray as xr
import winds
from common import *

def load_v2(var):
    da = xr.open_dataarray(os.path.join(winds.D, f"20crv2_{var}.nc"))
    da = da.sel(level=[l for l in da.level.values if 600 <= l <= 1000]).sortby("level")
    da = da.assign_coords(logp=("level", np.log(da.level.values))).swap_dims(level="logp")
    return da.sortby("lat").sortby("lon")

def legs():
    lae, how, p = PLACES["Lae"], PLACES["Howland"], P0718_DM
    df = winds.along_route([lae, p, how], [0.0, 7.3, 19.2], winds.alt_profile)
    l1, l2 = df[df.gmt < 7.3], df[df.gmt >= 7.3]
    cr = df[(df.gmt >= 8) & (df.gmt <= 18)]
    wd, ws = wind_from(cr.u.mean(), cr.v.mean())
    return dict(headwind_leg1_kt=round(float(l1.headwind.mean()), 1), headwind_leg2_kt=round(float(l2.headwind.mean()), 1),
                cross_right_leg2_kt=round(float(l2.cross_right.mean()), 1), mean_wind_08_18gmt_from_deg=round(float(wd)), mean_wind_08_18gmt_kt=round(float(ws), 1))

def at(p, h, ft):
    u = winds.sample(winds.U, [h], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT; v = winds.sample(winds.V, [h], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT
    wd, ws = wind_from(u, v); return dict(from_deg=round(float(wd)), kt=round(float(ws), 1))

def main():
    out = {}
    out["20CRv3"] = dict(legs(), at_0718_fix_8000ft=at(P0718_DM, 7.3, 8000), howland_1912_1000ft=at(PLACES["Howland"], 19.2, 1000), howland_1912_8000ft=at(PLACES["Howland"], 19.2, 8000))
    winds.U, winds.V = load_v2("uwnd"), load_v2("vwnd")
    winds.SU, winds.SV = winds.U * 0, winds.V * 0
    out["20CRv2"] = dict(legs(), at_0718_fix_8000ft=at(P0718_DM, 7.3, 8000), howland_1912_1000ft=at(PLACES["Howland"], 19.2, 1000), howland_1912_8000ft=at(PLACES["Howland"], 19.2, 8000))
    json.dump(out, open(os.path.join(winds.O, "winds_crosscheck.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
