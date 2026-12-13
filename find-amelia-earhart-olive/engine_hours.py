#!/usr/bin/env python3
"""Fuel left on the reef against the hours on the air.

The Gardner account has the radio fed by an engine run on the reef, so the fuel left on arrival sets how long
the aircraft could transmit. Supply: gallons left on arrival for the flight-and-fuel draws that reach Gardner
(same draws and seed as strength.py), turned into engine hours at 4, 6 and 10 US gallons an hour (a 550 hp
radial at fast idle; the true figure is not documented here, hence the range). Demand: the clock hours and
quarter hours in which the catalog has a credible reception, and the same for the physics-chosen core set
of core_set.py. Writes out/engine_hours.json"""
import os, sys, json
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt"); sys.path.insert(0, COB)
os.environ.pop("STEAMER_POS", None)
import sighting2d
from flight import schedule_gal, g
from common import PLACES, gc_dist
from strength import field_table

def main():
    d_tab, e_tab = field_table(); E = lambda d: np.interp(np.clip(d, 5, 500), d_tab, e_tab)
    rng = np.random.default_rng(2013); R = sighting2d.draws(); n = len(R["tas"]); V = R["tas"]; tc = R["t_cross"]; al = R["along"]
    v0 = rng.normal(130, 3, n); k = rng.uniform(0.30, 0.50, n); m = rng.lognormal(0, 0.05, n); scale = g(V / v0, k) * m; fuel0 = np.minimum(rng.normal(1100, 15, n), 1151.0)
    left = fuel0 - 100.0 * m - schedule_gal(tc, scale); flow = 38.0 * scale * rng.uniform(0.95, 1.15, n); t_dry = np.where(left > 0, tc + left / flow, np.nan)
    w = [x for x in json.load(open(os.path.join(COB, "out", "winds_summary.json")))["howland_winds"] if x["alt_ft"] == 1000 and x["gmt"] == 21][0]
    uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n)
    def gs_on(course):
        c = np.radians(course); return np.sqrt(np.clip(V ** 2 - (uu * np.cos(c) - vv * np.sin(c)) ** 2, 1, None)) + uu * np.sin(c) + vv * np.cos(c)
    gs = gs_on(157.0); gin = gs_on(78.0); d_gard = float(gc_dist(*PLACES["Howland"], *PLACES["Gardner (Nikumaroro)"])) + al
    u337 = np.array([np.sin(np.radians(337)), np.cos(np.radians(337))]); u078 = np.array([np.sin(np.radians(78)), np.cos(np.radians(78))])
    def dist(t, leave):
        px = al * u337[0] - np.clip(tc - t, 0, None) * gin * u078[0] - np.clip(t - leave, 0, None) * gs * u337[0]; py = al * u337[1] - np.clip(tc - t, 0, None) * gin * u078[1] - np.clip(t - leave, 0, None) * gs * u337[1]; return np.hypot(px, py)
    sel = ~np.isnan(tc) & (t_dry > 20.22) & (tc <= 19.3); out = dict(supply={}, demand={})
    late = np.maximum(tc, rng.uniform(20.25, 20.5, n))
    for label, leave, extra in (("turns SSE at once, all that reach Gardner", tc, None), ("turns SSE at once, closer at 2013 than at 1815", tc, "radio"), ("turns SSE after the 2013 GMT message", late, None)):
        t_arr = leave + d_gard / gs; reach = sel & (t_arr <= t_dry)
        if extra: reach &= E(dist(20.22, leave)) >= E(dist(18.25, leave))
        gal = ((t_dry - t_arr) * flow)[reach]; e = dict(n=int(reach.sum()), share_of_airborne_at_2013=round(float(reach.sum() / sel.sum()), 3), gallons_left_p5_p25_p50_p75_p95=[round(float(x)) for x in np.percentile(gal, [5, 25, 50, 75, 95])])
        for gph in (4, 6, 10): e[f"engine_hours_at_{gph}_gph_p5_p50_p95"] = [round(float(x), 1) for x in np.percentile(gal / gph, [5, 50, 95])]
        for need in (5.2, 10.2): e[f"share_with_fuel_for_{need}_engine_hours"] = {f"{gph} gph": round(float((gal / gph >= need).mean()), 2) for gph in (4, 6, 10)}
        out["supply"][label] = e; print(label, e)
    c = pd.read_csv(os.path.join(O, "core_set.csv"), parse_dates=["gmt"])
    for label, sub in (("credible receptions", c[c.credibility == "credible"]), ("core set (could arrive and could be sent)", c[c.core])):
        hrs = sub.gmt.dt.floor("h").nunique(); q = sub.gmt.dt.floor("15min").nunique(); byday = sub.groupby(sub.gmt.dt.day).gmt.apply(lambda s: int(s.dt.floor("15min").nunique())).to_dict()
        out["demand"][label] = dict(receptions=int(len(sub)), distinct_clock_hours=int(hrs), distinct_quarter_hours=int(q), quarter_hours_by_day={str(k): v for k, v in byday.items()}, hours_if_each_quarter_hour_is_15_min_of_engine=round(q / 4, 1)); print(label, out["demand"][label])
    json.dump(out, open(os.path.join(O, "engine_hours.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
