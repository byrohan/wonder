#!/usr/bin/env python3
"""Water over the reef strip (reef.py) in two time windows that carry weight in the Gardner account.

1. 2100-2315 GMT on each day from 2 to 9 July 1937: the hours TIGHAR's 2006 table assigns to 'Betty's notebook'
   (a Florida listener's notes of a woman's voice, undated, which speak of water rising and 'knee deep').
   On which days was there water over the strip in those hours, and was it rising?
2. The morning of 9 July, when USS Colorado's planes flew over Gardner (1800-2130 GMT brackets the flight for
   any ship time zone from +11 to +12).
Two sea-level cases as in reef_1937.py. Writes out/windows_1937.json"""
import os, json
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]; t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0
    out = dict(reef_flooding_level_m=z, betty_window_2100_2315_gmt={}, colorado_9_july={})
    for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r["msl_1937_about_record_mean_m"])):
        rows = {}
        for day in range(2, 10):
            w = (t[f"1937-07-{day:02d} 21:00":f"1937-07-{day:02d} 23:20"] + d - z).clip(lower=0)
            rows[f"{day} July"] = dict(depth_m_at_2100_2130_2230_2315=[round(float(w[f"1937-07-{day:02d} {hh}"]), 2) for hh in ("21:00", "21:30", "22:30", "23:10")], deepest_m=round(float(w.max()), 2),
                                       rising=bool(w.iloc[-1] > w.iloc[0] + 0.02), any_water=bool(w.max() > 0.02), reaches_knee_0p45m=bool(w.max() >= 0.45))
        out["betty_window_2100_2315_gmt"][name] = rows; print(name); [print("  ", k, v) for k, v in rows.items()]
        c = (t["1937-07-09 18:00":"1937-07-09 21:30"] + d - z).clip(lower=0); out["colorado_9_july"][name] = {str(k)[11:16]: round(float(v), 2) for k, v in c.iloc[::3].items()}; print("   9 July:", out["colorado_9_july"][name])
    json.dump(out, open(os.path.join(O, "windows_1937.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
