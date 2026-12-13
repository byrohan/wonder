#!/usr/bin/env python3
"""The radio bearings, each with three questions asked of it.

CORRECTION, 13 December 2026: the first row used to read "Midway 175 (4 July 1512)". That reading was
Mokapu's ("might be 175", relayed by Midway) and points 39 degrees from Gardner; see stations.py. Midway's own
175 was taken at 1103 GMT on 5 July on a steady carrier that lasted over two hours, and is added as a last row
(it has no catalog entry, so no reception probability; its depths are for 1103 and for two hours later).

Does it point at Gardner (stations.py)? Could a signal from Gardner have reached that station (TIGHAR's own
reception probability, catalog_probability.py)? Could the aircraft have been sending at that minute (water
over the reef strip, from the hindcast tide on the measured reef level)? The depth is given centrally and
over 18 combinations: reef level -0.12 / +0.02 / +0.04 m, tide timing -20 / 0 / +20 min, sea level as now or
0.128 m lower. Writes out/bearings_tide.json"""
import os, json, itertools
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
IDS = {"41512PY": "Mokapu 175 (4 July 1512, relayed by Midway, doubtful)", "41523PU": "Mokapu 213 (4 July 1523)", "50630PU": "Mokapu 215 (5 July 0630)", "50638PY": "Midway 201 (5 July 0638)", "51105HD": "Howland 167 (5 July 1105 (SSE or NNW magnetic))", "51223WD": "Wake 144 (5 July 1223)"}

def main():
    c = pd.read_csv(os.path.join(O, "core_set.csv"), parse_dates=["gmt"]).set_index("id"); st = json.load(open(os.path.join(O, "stations.json")))["places"]["Gardner (Nikumaroro)"]["bearings"]
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); th = (t.gmt - pd.Timestamp("1937-07-02")).dt.total_seconds().values / 3600; lv = t.tide_ocean_mm.values / 1000.0; z0 = json.load(open(os.path.join(O, "reef_1937.json")))["z_m"]; rows = []
    def depth(h): return [max(float(np.interp(h - s / 60, th, lv)) + m - z, 0) for z, s, m in itertools.product((-0.12, 0.02, 0.04), (-20, 0, 20), (0.0, -0.128))]
    for i, label in list(IDS.items()) + [(None, "Midway 175 (5 July 1103, two-hour carrier, doubtful)")]:
        g = c.loc[i].gmt if i else pd.Timestamp("1937-07-05 11:03"); h = (g - pd.Timestamp("1937-07-02")).total_seconds() / 3600; deps = depth(h)
        j = int(np.argmin(np.abs(th - h))); day = slice(max(j - 72, 0), j + 72); hw = th[day][np.argmax(lv[day])]
        e = dict(bearing=label, off_gardner_deg=st[label]["off_deg"], tighar_reception_probability=float(c.loc[i].p) if i else None, water_over_strip_m=round(max(float(np.interp(h, th, lv)) - z0, 0), 2), water_with_lower_1937_sea_level_m=round(max(float(np.interp(h, th, lv)) - 0.128 - z0, 0), 2), water_min_max_over_18_combinations_m=[round(min(deps), 2), round(max(deps), 2)], hours_from_nearest_high_water=round(float(h - hw), 1))
        if not i: d2 = depth(h + 2); e["water_two_hours_later_m"] = round(max(float(np.interp(h + 2, th, lv)) - z0, 0), 2); e["water_two_hours_later_min_max_m"] = [round(min(d2), 2), round(max(d2), 2)]
        e["passes_all_three"] = bool(i and e["off_gardner_deg"] <= (11.25 if "Howland" in label else 5) and e["tighar_reception_probability"] >= 0.5 and e["water_over_strip_m"] <= 0.10); rows.append(e); print(e)
    json.dump(rows, open(os.path.join(O, "bearings_tide.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
