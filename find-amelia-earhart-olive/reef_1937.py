#!/usr/bin/env python3
"""Water over the reef flat north of the Norwich City wreck in July 1937.

Combines the satellite flooding level of that strip (reef.py, out/reef.json) with the 1937 tide hindcast
(gardner_tide.py). The satellite level is about the 1972-2026 mean sea level; 1937 mean sea level was lower.
Two bounds are carried: no change, and the Kanton gauge's own linear trend run back to 1937.
Assumes the reef surface itself has not changed. Writes out/reef_1937.json"""
import os, json
import numpy as np, pandas as pd
from tide import load

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    r = json.load(open(os.path.join(O, "reef.json"))); k = "strip_100_700m_north_of_wreck_within_150m_of_its_longitude"; z = r[k]["z_median_m"]; z_alt = r[k]["z_median_tide_only_m"]; zlo, zhi = r[k]["z_p10_p90_m"]
    s = load().dropna(); ann = s.resample("YS").mean()[s.resample("YS").count() > 6000]; yrs = ann.index.year.values.astype(float); slope, icpt = np.polyfit(yrs, ann.values, 1)
    mean_all = float(s.mean()); msl_1937 = (slope * 1937.5 + icpt - mean_all) / 1000.0                     # 1937 mean sea level about the record mean, by extrapolation
    out = dict(strip=k, z_m=z, z_tide_only_m=z_alt, z_p10_p90_m=[zlo, zhi], kanton_trend_mm_per_yr=round(float(slope), 2), years_used=int(len(ann)), msl_1937_about_record_mean_m=round(msl_1937, 3))
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0
    cases = {"no_sea_level_change": 0.0, "kanton_trend_back_to_1937": msl_1937}
    for name, d in cases.items():
        lvl = t + d; c = {}
        for ts in ("1937-07-02 17:50", "1937-07-02 19:10", "1937-07-02 20:10", "1937-07-02 21:00", "1937-07-02 22:00", "1937-07-02 22:30", "1937-07-02 23:00", "1937-07-03 00:00", "1937-07-03 01:00", "1937-07-03 02:00", "1937-07-03 03:00", "1937-07-03 04:00"):
            c[ts[5:]] = dict(sea_level_m=round(float(lvl[ts]), 2), depth_over_strip_m=round(max(0.0, float(lvl[ts]) - z), 2), depth_in=round(max(0.0, float(lvl[ts]) - z) / 0.0254, 1))
        day = lvl["1937-07-02 18:00":"1937-07-03 06:00"]; wet = day[day > z]
        c["strip_under_water_from_to_gmt"] = [str(wet.index[0])[5:16], str(wet.index[-1])[5:16]]; c["deepest_m"] = round(float(day.max() - z), 2)
        c["with_z_p90"] = dict(under_water_from=str(day[day > zhi].index[0])[5:16] if (day > zhi).any() else None, depth_at_2230=round(max(0.0, float(lvl["1937-07-02 22:30"]) - zhi), 2), depth_at_0000=round(max(0.0, float(lvl["1937-07-03 00:00"]) - zhi), 2))
        sig = pd.read_csv(os.path.join(O, "signals_with_tide.csv"), parse_dates=["gmt"]); cr = sig[sig.credibility == "credible"]; dep = np.clip(np.interp((cr.gmt - t.index[0]).dt.total_seconds(), (t.index - t.index[0]).total_seconds(), lvl.values) - z, 0, None)
        c["credible_receptions"] = dict(n=int(len(cr)), strip_dry=int((dep == 0).sum()), depth_over_0p3m=int((dep > 0.3).sum()), depth_over_0p61m_prop_clearance=int((dep > 0.61).sum()), deepest_m=round(float(dep.max()), 2))
        out[name] = c; print(name, json.dumps(c)[:1500])
    out["tighar_2006_aircraft_height_about_msl_m"] = round((52 - 26.5) * 0.0254, 2); print({k2: v for k2, v in out.items() if not isinstance(v, dict)})
    json.dump(out, open(os.path.join(O, "reef_1937.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
