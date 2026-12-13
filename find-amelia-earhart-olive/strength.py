#!/usr/bin/env python3
"""Signal strength as a ruler: what Itasca's own strength figures allow for a run down the line.

Itasca logged the aircraft's 3105 kHz voice at strength 3 at 1744 GMT, strength 4 at 1815 GMT ("about 100
miles out") and strength 5, the top of the scale, at 1912, 1928-30 and 2013 GMT. After sunrise (1745 GMT at
Howland) a 3 MHz signal over a few hundred miles of sea travels as a ground wave, which weakens steadily with
distance. NTIA's public LF/MF model (proplib-lfmf) gives the fall-off. The test needs no absolute calibration:
same aircraft, same transmitter, same receiver, so a strength 5 at 2013 means the aircraft was then closer
to the ship than it had been at 1815, when it was logged at strength 4.

Applied to the flight-and-fuel draws of arrival.py: which of the flights that turn down the line for Gardner on
first meeting it are still closer to Howland at 2013 than they were at 1815, and what tide do those find?
Writes out/strength.json"""
import os, sys, json, itertools
import numpy as np, pandas as pd
from ITS.Propagation import LFMF

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt"); sys.path.insert(0, COB)
os.environ.pop("STEAMER_POS", None)
import sighting2d
from flight import schedule_gal, g
from common import PLACES, gc_dist

def field_table():
    """Ground-wave field strength (dB above 1 microvolt per metre, 10 W radiated) against distance over sea water."""
    d = np.array([5, 10, 20, 30, 40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 350, 400, 500], float)
    e = np.array([LFMF.LFMF(50.0, 15.0, 3.105, 10.0, 350.0, x * 1.852, 70.0, 5.0, LFMF.Polarization.Vertical).E__dBuVm for x in d]); return d, e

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
        """nm from Howland at GMT hour t: inbound on 078 until the line is met at tc, waits there until `leave`, then SSE down the line."""
        px = al * u337[0] - np.clip(tc - t, 0, None) * gin * u078[0] - np.clip(t - leave, 0, None) * gs * u337[0]
        py = al * u337[1] - np.clip(tc - t, 0, None) * gin * u078[1] - np.clip(t - leave, 0, None) * gs * u337[1]; return np.hypot(px, py)
    tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); th = (tide.gmt - pd.Timestamp("1937-07-02")).dt.total_seconds().values / 3600; lv = tide.tide_ocean_mm.values / 1000.0; r37 = json.load(open(os.path.join(O, "reef_1937.json"))); z = r37["z_m"]
    sel = ~np.isnan(tc) & (t_dry > 20.22) & (tc <= 19.3)
    out = dict(itasca_strengths={"1744": 3, "1815": 4, "1912": 5, "1928": 5, "2013": 5}, ground_wave_3105kHz_sea=dict(nm=d_tab.tolist(), dB_uV_per_m_10W=[round(float(x), 1) for x in e_tab],
               drop_from_20nm_dB={str(int(a)): round(float(E(20) - E(a)), 1) for a in (60, 100, 150, 200, 250, 300)}), n=int(sel.sum()), rules={})
    print(out["ground_wave_3105kHz_sea"]["drop_from_20nm_dB"])
    for rule, leave in (("turns SSE at once on meeting the line", tc), ("turns SSE after the 2013 GMT message", np.maximum(tc, rng.uniform(20.25, 20.5, n)))):
        t_arr = leave + d_gard / gs; reach = sel & (t_arr <= t_dry); d1815 = dist(18.25, leave); d1912 = dist(19.2, leave); d2013 = dist(20.22, leave); ddb = E(d2013) - E(d1815)
        e = dict(reach_gardner=int(reach.sum()), nm_from_howland_at_1815_p5_p50_p95=[round(float(x)) for x in np.percentile(d1815[reach], [5, 50, 95])], nm_at_1912_p5_p50_p95=[round(float(x)) for x in np.percentile(d1912[reach], [5, 50, 95])], nm_at_2013_p5_p50_p95=[round(float(x)) for x in np.percentile(d2013[reach], [5, 50, 95])],
                 field_at_2013_minus_field_at_1815_dB_p5_p50_p95=[round(float(x), 1) for x in np.percentile(ddb[reach], [5, 50, 95])], tests={})
        for name, ok in (("closer at 2013 than at 1815 (strength 5 against strength 4)", d2013 < d1815), ("at least 6 dB stronger at 2013 than at 1815", ddb >= 6), ("at least 6 dB stronger, and within 6 dB of the 1912 level", (ddb >= 6) & (E(d2013) >= E(d1912) - 6))):
            c = reach & ok; ta = t_arr[c]; t = dict(share_of_those_reaching=round(float(c.sum() / max(reach.sum(), 1)), 4), n=int(c.sum()))
            if c.sum() >= 30:
                t["arrival_gmt_h_p5_p50_p95"] = [round(float(x), 2) for x in np.percentile(ta, [5, 50, 95])]; t["nm_along_line_where_met_p5_p50_p95"] = [round(float(x)) for x in np.percentile(al[c], [5, 50, 95])]; t["met_line_gmt_h_p5_p50_p95"] = [round(float(x), 2) for x in np.percentile(tc[c], [5, 50, 95])]
                for nm_, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r37["msl_1937_about_record_mean_m"])):
                    dep = np.clip(np.interp(ta, th, lv) + d - z, 0, None); t[nm_] = dict(share_with_strip_bare=round(float((dep == 0).mean()), 4), share_up_to_0p10m=round(float((dep <= 0.1).mean()), 4), median_depth_m=round(float(np.median(dep)), 2))
                rows = []                                                       # the same 36 combinations as arrival_sensitivity.py
                for zz, shift, msl, usable in itertools.product((-0.12, 0.02, 0.04), (-20, 0, 20), (0.0, -0.128), (0.0, 0.10)):
                    dep = np.clip(np.interp(ta - shift / 60.0, th, lv) + msl - zz, 0, None); rows.append((usable, float((dep <= usable).mean()), float(np.median(dep))))
                t["over_36_combinations"] = dict(bare_reef_share_min_max=[round(min(r[1] for r in rows if r[0] == 0.0), 4), round(max(r[1] for r in rows if r[0] == 0.0), 4)], up_to_0p10m_share_min_max=[round(min(r[1] for r in rows if r[0] > 0), 4), round(max(r[1] for r in rows if r[0] > 0), 4)], median_depth_m_min_max=[round(min(r[2] for r in rows), 2), round(max(r[2] for r in rows), 2)])
            e["tests"][name] = t
        out["rules"][rule] = e; print(rule); print(json.dumps(e, indent=1))
    json.dump(out, open(os.path.join(O, "strength.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
