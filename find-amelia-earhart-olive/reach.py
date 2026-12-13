#!/usr/bin/env python3
"""Where could the remaining fuel take the aircraft after the last radio message?

The same 380,000 flight-and-fuel draws as arrival.py (see there for what is borrowed from the neighbouring
find-amelia-earhart-cobalt folder). Each draw has a place on the 157/337 line, an airspeed, a fuel state and a
wind. For 14 islands in every direction (Phoenix group, Gilberts, Marshalls) this gives the share of draws
that could reach each one, leaving either on meeting the line or after the 2013 GMT message, and when they
would arrive. One wind (20CRv3 at Howland, 1,000 ft, 2100 GMT, with its ensemble spread) is used for every
leg, which is a simplification for the long legs west. Writes out/reach.json"""
import os, sys, json
import numpy as np

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt"); sys.path.insert(0, COB)
os.environ.pop("STEAMER_POS", None)
import sighting2d
from flight import schedule_gal, g
from common import PLACES, gc_dist, gc_bearing, gc_dest

TARGETS = {"Baker": (0.195, 183.5217), "McKean": (-3.595, 185.875), "Gardner (Nikumaroro)": (-4.675, 185.483), "Canton": (-2.81, 188.28), "Hull (Orona)": (-4.51, 187.83),
           "Arorae (Gilberts)": (-2.63, 176.82), "Nikunau (Gilberts)": (-1.35, 176.45), "Tamana (Gilberts)": (-2.50, 175.98), "Beru (Gilberts)": (-1.33, 176.00), "Tabiteuea (Gilberts)": (-1.35, 174.80),
           "Tarawa (Gilberts)": (1.42, 173.00), "Butaritari (Gilberts)": (3.07, 172.80), "Mili (Marshalls)": (6.13, 171.92), "Jaluit (Marshalls)": (5.92, 169.64)}

def main():
    rng = np.random.default_rng(2013); R = sighting2d.draws(); n = len(R["tas"]); V = R["tas"]; tc = R["t_cross"]; al = R["along"]
    v0 = rng.normal(130, 3, n); k = rng.uniform(0.30, 0.50, n); m = rng.lognormal(0, 0.05, n); scale = g(V / v0, k) * m; fuel0 = np.minimum(rng.normal(1100, 15, n), 1151.0)
    left = fuel0 - 100.0 * m - schedule_gal(tc, scale); flow = 38.0 * scale * rng.uniform(0.95, 1.15, n); t_dry = np.where(left > 0, tc + left / flow, np.nan)
    w = [x for x in json.load(open(os.path.join(COB, "out", "winds_summary.json")))["howland_winds"] if x["alt_ft"] == 1000 and x["gmt"] == 21][0]
    uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n)
    hl = PLACES["Howland"]; plat, plon = gc_dest(hl[0], hl[1], np.where(al >= 0, 337.0, 157.0), np.abs(al))           # where each draw meets the line
    air = ~np.isnan(tc) & (t_dry > 20.22); t2013 = np.maximum(tc, rng.uniform(20.25, 20.5, n)); groups = (("all draws airborne at 2013 GMT", air), ("on the line by 1918 GMT and airborne at 2013", air & (tc <= 19.3)))
    out = dict(draws=n, wind_used=dict(u_kt=w["u_kt"], v_kt=w["v_kt"], spread_kt=w["spread_kt"]), groups={}, targets={})
    for gname, sel in groups:
        end = (t_dry[sel] - 20.22); out["groups"][gname] = dict(n=int(sel.sum()), hours_of_fuel_after_2013_p5_p50_p95=[round(float(x), 2) for x in np.percentile(end, [5, 50, 95])], still_air_range_nm_after_2013_p5_p50_p95=[round(float(x)) for x in np.percentile(end * V[sel], [5, 50, 95])])
    print(json.dumps(out["groups"], indent=1))
    for name, (la, lo) in TARGETS.items():
        d = gc_dist(plat, plon, la, lo); crs = np.radians(gc_bearing(plat, plon, la, lo)); tail = uu * np.sin(crs) + vv * np.cos(crs); cross = uu * np.cos(crs) - vv * np.sin(crs); gs = np.sqrt(np.clip(V ** 2 - cross ** 2, 1, None)) + tail
        e = dict(nm_from_howland=round(float(gc_dist(hl[0], hl[1], la, lo))), bearing_from_howland=round(float(gc_bearing(hl[0], hl[1], la, lo))), median_ground_speed_kt=round(float(np.median(gs[air]))))
        for gname, sel in groups:
            for rule, t0 in (("leaving on meeting the line", tc), ("leaving after the 2013 GMT message", t2013)):
                ta = t0 + d / gs; ok = sel & (ta <= t_dry); e[f"{gname} | {rule}"] = dict(share_reaching=round(float(ok.sum() / sel.sum()), 4), median_arrival_gmt_h=round(float(np.median(ta[ok])), 2) if ok.any() else None, median_hours_needed=round(float(np.median((d / gs)[sel])), 2))
        out["targets"][name] = e; a = e["on the line by 1918 GMT and airborne at 2013 | leaving after the 2013 GMT message"]; b = e["on the line by 1918 GMT and airborne at 2013 | leaving on meeting the line"]; c = e["all draws airborne at 2013 GMT | leaving after the 2013 GMT message"]
        print(f"{name:24s} {e['nm_from_howland']:4d} nm brg {e['bearing_from_howland']:3d} gs {e['median_ground_speed_kt']:3d} | on line by 1918: at once {b['share_reaching']:.3f}, after 2013 {a['share_reaching']:.3f} (needs {a['median_hours_needed']} h) | all, after 2013 {c['share_reaching']:.3f}")
    json.dump(out, open(os.path.join(O, "reach.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
