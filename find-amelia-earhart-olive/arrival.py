#!/usr/bin/env python3
"""If the aircraft did turn down the 157/337 line for Gardner, when would it get there and how much water
would be on the reef?

Joins two independent pieces: the flight and fuel Monte Carlo of the neighbouring folder
find-amelia-earhart-cobalt (380,000 draws: dead reckoning through 20CRv3 winds, Kelly Johnson fuel schedule;
see its endgame.py, whose fuel and ground-speed lines are repeated here) and this folder's reef flooding level
and 1937 tide. For every draw that can reach Gardner: arrival time, and water depth over the reef strip north
of the Norwich City wreck at that time. Needs both folders checked out and the cobalt folder's data fetched
(fetch_20cr.py, winds.py). Writes out/arrival.json"""
import os, sys, json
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
    gs = np.sqrt(np.clip(V ** 2 - (uu * np.cos(crs) - vv * np.sin(crs)) ** 2, 1, None)) + uu * np.sin(crs) + vv * np.cos(crs)
    d_gard = float(gc_dist(*PLACES["Howland"], *PLACES["Gardner (Nikumaroro)"])) + al
    tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); th = (tide.gmt - pd.Timestamp("1937-07-02")).dt.total_seconds().values / 3600; r37 = json.load(open(os.path.join(O, "reef_1937.json")))
    z = r37["z_m"]; out = dict(draws=n, reef_flooding_level_m=z, cases=[])
    air = ~np.isnan(tc) & (t_dry > 20.22)                               # still airborne at the 2013 GMT message
    for group, sel in (("all draws airborne at 2013 GMT", air), ("on the line by 1918 GMT and airborne at 2013", air & (tc <= 19.3))):
        for rule, t_leave in (("turns SSE at once on meeting the line", tc), ("turns SSE after the 2013 GMT message", np.maximum(tc, rng.uniform(20.25, 20.5, n)))):
            t_arr = t_leave + d_gard / gs; reach = sel & (t_arr <= t_dry); ta = t_arr[reach]
            e = dict(group=group, rule=rule, n=int(sel.sum()), reach_gardner=int(reach.sum()), share_reaching=round(float(reach.sum() / max(sel.sum(), 1)), 3),
                     arrival_gmt_h_p5_p25_p50_p75_p95=[round(float(x), 2) for x in np.percentile(ta, [5, 25, 50, 75, 95])] if ta.size else None)
            for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r37["msl_1937_about_record_mean_m"])):
                lvl = np.interp(ta, th, tide.tide_ocean_mm.values / 1000.0) + d; dep = np.clip(lvl - z, 0, None)
                e[name] = dict(share_of_arrivals_with_strip_dry=round(float((dep == 0).mean()), 3), share_with_under_0p1m=round(float((dep < 0.1).mean()), 3), share_with_over_0p2m=round(float((dep > 0.2).mean()), 3),
                               depth_m_p5_p50_p95=[round(float(x), 2) for x in np.percentile(dep, [5, 50, 95])], share_of_group_reaching_a_dry_strip=round(float((dep == 0).sum() / max(sel.sum(), 1)), 4))
            out["cases"].append(e); print(json.dumps(e))
    json.dump(out, open(os.path.join(O, "arrival.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
