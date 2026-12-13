#!/usr/bin/env python3
"""How much does the signal-strength test of strength.py lean on a steady radio link?

strength.py asks that the aircraft be closer to Itasca at 2013 GMT (strength 5) than at 1815 (strength 4),
which assumes the same transmitter, aerial, height and receiver setting at both times. Here the link is
allowed to differ: the ground-wave field at 2013 must be at least M dB above the field at 1815, for M from
-6 (the link was 6 dB better at 2013 for reasons other than distance, so she could be farther off) to +6 (one
strength step taken at face value). Same draws and seed as strength.py. Writes out/strength_gain.json"""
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
    tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); th = (tide.gmt - pd.Timestamp("1937-07-02")).dt.total_seconds().values / 3600; lv = tide.tide_ocean_mm.values / 1000.0; r37 = json.load(open(os.path.join(O, "reef_1937.json"))); z = r37["z_m"]
    sel = ~np.isnan(tc) & (t_dry > 20.22) & (tc <= 19.3); leave = tc; t_arr = leave + d_gard / gs; reach = sel & (t_arr <= t_dry); d1815 = dist(18.25, leave); d2013 = dist(20.22, leave); ddb = E(d2013) - E(d1815)
    out = dict(rule="turns SSE at once on meeting the line", reach_gardner=int(reach.sum()), margins={})
    for M in (-12, -9, -6, -3, 0, 3, 6):
        c = reach & (ddb >= M); ta = t_arr[c]; e = dict(share_of_those_reaching=round(float(c.sum() / reach.sum()), 3), n=int(c.sum()), nm_from_howland_at_2013_p50_p95=[round(float(x)) for x in np.percentile(d2013[c], [50, 95])], arrival_gmt_h_p5_p50_p95=[round(float(x), 2) for x in np.percentile(ta, [5, 50, 95])])
        for nm_, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r37["msl_1937_about_record_mean_m"])):
            dep = np.clip(np.interp(ta, th, lv) + d - z, 0, None); e[nm_] = dict(share_with_strip_bare=round(float((dep == 0).mean()), 3), share_up_to_0p10m=round(float((dep <= 0.1).mean()), 3), median_depth_m=round(float(np.median(dep)), 2))
        out["margins"][f"{M:+d} dB"] = e; print(f"{M:+d} dB", e)
    json.dump(out, open(os.path.join(O, "strength_gain.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
