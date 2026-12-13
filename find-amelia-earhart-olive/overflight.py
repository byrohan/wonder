#!/usr/bin/env python3
"""Water over the reef strip when USS Colorado's planes were over Gardner on 9 July 1937.

Both the senior aviator's report (Lambrecht) and the captain's (Friedell) give the launch as 0700 ship's time,
Friedell at 3 deg 54 min S, 174 deg 46 min W, towards McKean, then Gardner. Neither gives the ship's time zone
or the time over Gardner, so both are bracketed here: zone +11, +11.5 (the zone Itasca kept) or +12; cruise
speed 85 to 105 kt; 10 minutes over McKean; 20 minutes over Gardner. Writes out/overflight.json"""
import os, json, math
import pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
LAUNCH = (-(3 + 54 / 60), -(174 + 46 / 60)); MCKEAN = (-3.595, -174.125); GARDNER = (-4.675, -174.518)

def nm(a, b):
    p1, p2 = math.radians(a[0]), math.radians(b[0]); dl = math.radians(b[1] - a[1]); x = math.sin(p1) * math.sin(p2) + math.cos(p1) * math.cos(p2) * math.cos(dl); return math.degrees(math.acos(max(-1, min(1, x)))) * 60

def main():
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]
    d1, d2 = nm(LAUNCH, MCKEAN), nm(MCKEAN, GARDNER); out = dict(launch_to_mckean_nm=round(d1), mckean_to_gardner_nm=round(d2), high_water_gmt="1810 (+0.73 m)", cases=[])
    for zone in (11.0, 11.5, 12.0):
        for kt in (85, 105):
            arr = pd.Timestamp("1937-07-09 07:00") + pd.Timedelta(hours=zone) + pd.Timedelta(hours=(d1 + d2) / kt) + pd.Timedelta(minutes=10); dep = arr + pd.Timedelta(minutes=20); e = dict(zone=f"+{zone:g}", cruise_kt=kt, over_gardner_gmt=f"{arr:%H%M}-{dep:%H%M}")
            for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r["msl_1937_about_record_mean_m"])):
                w = (t[arr.round("10min"):dep.round("10min")] + d - z).clip(lower=0); e[name + "_depth_m"] = [round(float(w.iloc[0]), 2), round(float(w.iloc[-1]), 2)]
            out["cases"].append(e); print(e)
    json.dump(out, open(os.path.join(O, "overflight.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
