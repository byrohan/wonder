#!/usr/bin/env python3
"""When, from 2 to 9 July 1937, was the way from the reef strip to the beach on bare rock?

moat.py and section 5 put the reef beside the beach about 0.4 m lower than the strip: it is bare only with the
sea below about -0.4 m (tried here: -0.36, -0.40, the two fitted values). For each GMT day the hindcast gives
the minutes below that level and the times, in the two sea-level cases (no change since 1937, and 0.128 m
lower). Local time at Gardner is taken as GMT minus 11 h 38 min (its longitude). Writes out/crossing.json"""
import os, json
import numpy as np, pandas as pd

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

def main():
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; d = json.load(open(os.path.join(O, "reef_1937.json")))["msl_1937_about_record_mean_m"]
    g = pd.date_range("1937-07-02 00:00", "1937-07-10 00:00", freq="1min"); x = np.interp((g - t.index[0]).total_seconds(), (t.index - t.index[0]).total_seconds().values, t.values); out = {}
    for case, off in (("no change since 1937", 0.0), ("sea 0.128 m lower in 1937", d)):
        for lim in (-0.36, -0.40):
            rows = []
            for day in pd.date_range("1937-07-02", "1937-07-09"):
                m = (g >= day) & (g < day + pd.Timedelta(days=1)) & (x + off < lim); idx = np.where(m)[0]; wins = []
                if len(idx):
                    for seg in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
                        wins.append(f"{g[seg[0]].strftime('%H%M')}-{g[seg[-1]].strftime('%H%M')}")
                rows.append(dict(day=str(day.date()), minutes=int(m.sum()), windows_gmt=wins, lowest_m=round(float((x + off)[(g >= day) & (g < day + pd.Timedelta(days=1))].min()), 2)))
            out[f"{case}, bare below {lim} m"] = rows; print(case, lim, [(r["day"][8:], r["minutes"], r["windows_gmt"]) for r in rows])
    json.dump(out, open(os.path.join(O, "crossing.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
