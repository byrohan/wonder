#!/usr/bin/env python3
"""How far can the arrival result (arrival.py) be pushed by its own uncertainties?

Varies together: the reef flooding level (the range found in reef_sensitivity.py, -0.12 to +0.04 m), the timing
of the tide (20 minutes either way), mean sea level in 1937 (today's, or 0.13 m lower), and what counts as a
usable reef (bare, or up to 0.10 m of water). 36 combinations for each of two leaving rules. Draws on the line
by 1918 GMT and airborne at 2013. Writes out/arrival_sensitivity.json"""
import os, sys, json, itertools
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt"); sys.path.insert(0, COB)
os.environ.pop("STEAMER_POS", None)
import sighting2d
from flight import schedule_gal, g
from common import PLACES, gc_dist

def main():
    rng = np.random.default_rng(2013); R = sighting2d.draws(); n = len(R["tas"]); V = R["tas"]; tc = R["t_cross"]; al = R["along"]
    v0 = rng.normal(130, 3, n); k = rng.uniform(0.30, 0.50, n); m = rng.lognormal(0, 0.05, n); scale = g(V / v0, k) * m; fuel0 = np.minimum(rng.normal(1100, 15, n), 1151.0)
    left = fuel0 - 100.0 * m - schedule_gal(tc, scale); flow = 38.0 * scale * rng.uniform(0.95, 1.15, n); t_dry = np.where(left > 0, tc + left / flow, np.nan)
    w = [x for x in json.load(open(os.path.join(COB, "out", "winds_summary.json")))["howland_winds"] if x["alt_ft"] == 1000 and x["gmt"] == 21][0]
    uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); crs = np.radians(157.0)
    gs = np.sqrt(np.clip(V ** 2 - (uu * np.cos(crs) - vv * np.sin(crs)) ** 2, 1, None)) + uu * np.sin(crs) + vv * np.cos(crs); d_gard = float(gc_dist(*PLACES["Howland"], *PLACES["Gardner (Nikumaroro)"])) + al
    tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); th = (tide.gmt - pd.Timestamp("1937-07-02")).dt.total_seconds().values / 3600; lv = tide.tide_ocean_mm.values / 1000.0
    sel = ~np.isnan(tc) & (t_dry > 20.22) & (tc <= 19.3); out = dict(n=int(sel.sum()), rules={})
    for rule, t_leave in (("turns SSE at once on meeting the line", tc), ("turns SSE after the 2013 GMT message", np.maximum(tc, rng.uniform(20.25, 20.5, n)))):
        t_arr = t_leave + d_gard / gs; reach = sel & (t_arr <= t_dry); ta = t_arr[reach]; rows = []
        for z, shift, msl, usable in itertools.product((-0.12, 0.02, 0.04), (-20, 0, 20), (0.0, -0.128), (0.0, 0.10)):
            dep = np.clip(np.interp(ta - shift / 60.0, th, lv) + msl - z, 0, None)            # shift > 0: the tide runs that many minutes late
            rows.append(dict(reef_level_m=z, tide_late_min=shift, msl_offset_m=msl, usable_up_to_m=usable, share_of_arrivals_usable=round(float((dep <= usable).mean()), 4), share_of_group=round(float((dep <= usable).sum() / sel.sum()), 4), median_depth_m=round(float(np.median(dep)), 2)))
        s = [r["share_of_arrivals_usable"] for r in rows]; best = max(rows, key=lambda r: r["share_of_arrivals_usable"]); worst = min(rows, key=lambda r: r["share_of_arrivals_usable"])
        bare = [r["share_of_arrivals_usable"] for r in rows if r["usable_up_to_m"] == 0.0]; film = [r["share_of_arrivals_usable"] for r in rows if r["usable_up_to_m"] == 0.10]
        out["rules"][rule] = dict(reach=int(reach.sum()), share_usable_min_max=[min(s), max(s)], bare_reef_min_max=[min(bare), max(bare)], up_to_0p10m_min_max=[min(film), max(film)], median_depth_min_max=[min(r["median_depth_m"] for r in rows), max(r["median_depth_m"] for r in rows)], most_favourable=best, least_favourable=worst, all=rows)
        print(rule, {k: v for k, v in out["rules"][rule].items() if k != "all"})
    json.dump(out, open(os.path.join(O, "arrival_sensitivity.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
