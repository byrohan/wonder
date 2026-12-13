#!/usr/bin/env python3
"""Every high water at Gardner from the landing day to the Navy flyover, 1-10 July 1937, and the depth of water
it put on the reef strip (strip level +0.02 m, section 35). New moon was on 8 July, so each day's high water
stood higher than the last. Two sea-level cases as elsewhere: no change since 1937, and 0.128 m lower.
Writes out/high_waters.json"""
import os, json
import numpy as np, pandas as pd
from scipy.signal import argrelextrema
from gardner_tide import predictor

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); LON = -174.54; STRIP = 0.02; LOWER = 0.128

def main():
    f, _ = predictor("ocean"); g = pd.date_range("1937-07-01 18:00", "1937-07-11 00:00", freq="5min"); s = np.asarray(f(g)) / 1000.0
    rows = [dict(gmt=g[k].strftime("%d %H%M"), local_solar=(g[k] + pd.Timedelta(hours=LON / 15)).strftime("%d %H%M"), sea_m=round(float(s[k]), 2), water_on_strip_m=round(float(s[k]) - STRIP, 2), water_on_strip_lower_case_m=round(float(s[k]) - LOWER - STRIP, 2)) for k in argrelextrema(s, np.greater, order=24)[0]]
    hi = max(rows, key=lambda r: r["sea_m"]); first = next(r for r in rows if r["gmt"] >= "02 2013")
    out = dict(high_waters=rows, highest=hi, first_after_last_message=first, rise_of_high_water_m=round(hi["sea_m"] - first["sea_m"], 2), hours_under_water_per_day={d: round(float((s[(g >= f"1937-07-{d:02d}") & (g < f"1937-07-{d + 1:02d}")] > STRIP).mean() * 24), 1) for d in range(2, 10)})
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "high_waters.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
