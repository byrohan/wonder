#!/usr/bin/env python3
"""Was the beach beside the reef strip in the shadow of the vegetation when the Navy planes flew over on 9 July?

The beach of section 33 faces west and is 20 to 30 m wide, with scrub and trees behind it to the east. The
overflight was in the morning (1913 to 2048 GMT over the island, section 19), with the Sun low in the
east-north-east. For each time: the Sun's elevation and azimuth (low-precision formula of daylight.py) and how
far west of the vegetation edge its shadow reached, for vegetation 3, 6, 10 and 15 m tall (the height is not
measured here). Writes out/shadow.json"""
import os, json
from math import sin, cos, tan, asin, atan2, radians as R, degrees as Dg
import pandas as pd
from daylight import sun, LAT, LON

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

def main():
    out = []
    for hhmm in ("1913", "1930", "1945", "2000", "2015", "2030", "2048"):
        t = int(hhmm[:2]) + int(hhmm[2:]) / 60; jd = pd.Timestamp("1937-07-09").to_julian_date() + t / 24; dec, eot = sun(jd); noon_app = 12 - LON / 15 - eot / 60
        H = R(15 * (t - noon_app)); el = asin(sin(R(LAT)) * sin(dec) + cos(R(LAT)) * cos(dec) * cos(H)); az = Dg(atan2(-sin(H), tan(dec) * cos(R(LAT)) - sin(R(LAT)) * cos(H))) % 360
        west = sin(R(az)) / tan(el)                                             # metres of shadow toward due west per metre of height
        row = dict(gmt=hhmm, sun_elevation_deg=round(Dg(el), 1), sun_azimuth_deg=round(az, 1), shadow_west_m_per_m_height=round(west, 2), **{f"shadow_west_m_for_{hgt}m": round(west * hgt, 1) for hgt in (3, 6, 10, 15)}); out.append(row); print(row)
    json.dump(out, open(os.path.join(O, "shadow.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
