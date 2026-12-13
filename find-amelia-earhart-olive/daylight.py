#!/usr/bin/env python3
"""Sunrise and sunset at Gardner on 2 July 1937, against the first opening of the way to the beach.

Standard low-precision solar position (mean longitude, mean anomaly, equation of centre; good to about a
minute of time), Sun's upper limb on the horizon with 34' refraction. Writes out/daylight.json"""
import os, json
from math import sin, cos, tan, asin, acos, atan2, radians as R, degrees as Dg, floor
import pandas as pd

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); LAT, LON = -4.675, -174.52

def sun(jd):
    n = jd - 2451545.0; L = (280.460 + 0.9856474 * n) % 360; g = R((357.528 + 0.9856003 * n) % 360); lam = R(L + 1.915 * sin(g) + 0.020 * sin(2 * g)); eps = R(23.439 - 0.0000004 * n)
    ra = Dg(atan2(cos(eps) * sin(lam), cos(lam))) % 360; dec = asin(sin(eps) * sin(lam)); eot_min = 4 * (((L - ra + 180) % 360) - 180); return dec, eot_min

def main():
    out = {}
    for day in ("1937-07-02", "1937-07-03"):
        jd0 = pd.Timestamp(day + " 12:00").to_julian_date(); noon = 12 - LON / 15                                     # hours GMT of local mean noon
        dec, eot = sun(jd0 + (noon - 12) / 24); noon_app = noon - eot / 60
        for name, alt in (("sun", -0.833), ("civil_twilight", -6.0)):
            H = Dg(acos((sin(R(alt)) - sin(R(LAT)) * sin(dec)) / (cos(R(LAT)) * cos(dec)))) / 15
            for ev, t in (("rise" if name == "sun" else "dawn", noon_app - H), ("set" if name == "sun" else "dusk", noon_app + H)):
                ts = pd.Timestamp(day) + pd.Timedelta(hours=t); out[f"{day} {name} {ev} GMT"] = ts.strftime("%d %b %H%M")
    c = json.load(open(os.path.join(O, "crossing.json"))); first = {k: v[1]["windows_gmt"][0] for k, v in c.items() if "-0.4 m" in k}; out["first_evening_opening_3_July_GMT"] = first
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "daylight.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
