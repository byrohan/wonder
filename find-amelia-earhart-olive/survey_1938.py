#!/usr/bin/env python3
"""Two checks against the New Zealand Pacific Aviation Survey of Gardner, December 1938 to February 1939.

E. W. Lee's engineer's report (TIGHAR Research Document 26) says an ordinary spring tide at Gardner rises
5 feet and names the ordinary spring tide of 6 December 1938; his contour plan gives that high water as 5.00
feet above its datum. This script hindcasts the tide for the party's stay with the same model used for July
1937 (gardner_tide.py) and prints the daily range, so the model's size can be compared with a 1938 observer.

The report also says the island was densely wooded with buka trees up to 60 feet high. The second table gives
the shadow such trees threw westward during the overflight of 9 July 1937 (as shadow.py, for 18.3 m).
Writes out/survey_1938.json"""
import os, json
from math import sin, cos, tan, asin, atan2, radians as R, degrees as Dg
import numpy as np, pandas as pd
from gardner_tide import predictor
from daylight import sun, LAT, LON

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

def main():
    f, _ = predictor("ocean"); g = pd.date_range("1938-12-01", "1939-02-06", freq="5min"); s = pd.Series(np.asarray(f(g)) / 1000.0, index=g)
    d = s.resample("1D").agg(["max", "min"]); d["range_m"] = d["max"] - d["min"]; d["range_ft"] = d["range_m"] / 0.3048
    out = dict(lee_report=dict(ordinary_spring_rise_ft=5, named_spring_tide="6 December 1938", lagoon_range_ft=2), hindcast_daily_range={str(k.date()): dict(high_m=round(float(v["max"]), 2), low_m=round(float(v["min"]), 2), range_m=round(float(v.range_m), 2), range_ft=round(float(v.range_ft), 2)) for k, v in d.loc["1938-12-03":"1938-12-10"].iterrows()},
               spring_peaks_during_stay=[dict(day=str(i.date()), range_ft=round(float(v) / 0.3048, 2)) for i, v in d.range_m.items() if v == d.range_m.loc[i - pd.Timedelta(days=3):i + pd.Timedelta(days=3)].max() and v > 1.0], mean_spring_peak_ft=None)
    pk = [p["range_ft"] for p in out["spring_peaks_during_stay"]]; out["mean_spring_peak_ft"] = round(float(np.mean(pk)), 2)
    sh = []
    for hhmm in ("1913", "1930", "1945", "2000", "2015", "2030", "2048"):
        t = int(hhmm[:2]) + int(hhmm[2:]) / 60; dec, eot = sun(pd.Timestamp("1937-07-09").to_julian_date() + t / 24); H = R(15 * (t - (12 - LON / 15 - eot / 60)))
        el = asin(sin(R(LAT)) * sin(dec) + cos(R(LAT)) * cos(dec) * cos(H)); az = Dg(atan2(-sin(H), tan(dec) * cos(R(LAT)) - sin(R(LAT)) * cos(H))) % 360; w = sin(R(az)) / tan(el)
        sh.append(dict(gmt=hhmm, shadow_west_m_for_60ft_trees=round(w * 18.288, 1), for_trees_20m_back_from_the_sand=round(max(w * 18.288 - 20, 0), 1), for_3m_scrub=round(w * 3, 1)))
    out["shadow_9_july_1937"] = sh; print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "survey_1938.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
