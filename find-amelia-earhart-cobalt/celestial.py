#!/usr/bin/env python3
"""Celestial geometry at Howland Island on the morning of 2 July 1937 (JPL DE421 via skyfield).
 - Sun azimuth/altitude through the morning: when was a sun line of position exactly 157/337?
 - Sunrise for an observer at sea level, 1,000 ft and 10,000 ft.
 - Moon and bright planets: was a second body available to cross the sun line into a fix?
Writes out/celestial.json and prints a table.  The ephemeris (17 MB) is downloaded to data/.
"""
import os, json
import numpy as np
from skyfield.api import Loader, wgs84
from common import PLACES

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data"); O = os.path.join(HERE, "out")
os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
load = Loader(D); ts = load.timescale(); eph = load("de421.bsp")
earth, sun, moon = eph["earth"], eph["sun"], eph["moon"]
BODIES = {"Sun": sun, "Moon": moon, "Venus": eph["venus"], "Jupiter": eph["jupiter barycenter"], "Saturn": eph["saturn barycenter"], "Mars": eph["mars"]}

def altaz(body, lat, lon, t):
    obs = earth + wgs84.latlon(lat, lon if lon <= 180 else lon - 360)
    alt, az, _ = obs.at(t).observe(body).apparent().altaz()
    return alt.degrees, az.degrees

def main():
    lat, lon = PLACES["Howland"]
    hrs = np.arange(14.0, 22.01, 0.25)
    t = ts.utc(1937, 7, 2, 0, hrs * 60.0)
    tab = {k: altaz(b, lat, lon, t) for k, b in BODIES.items()}
    rows = []
    for i, h in enumerate(hrs):
        r = dict(gmt=f"{int(h):02d}{int(round((h % 1) * 60)):02d}")
        for k in ("Sun", "Moon", "Venus", "Jupiter", "Saturn"):
            r[k + "_alt"] = round(float(tab[k][0][i]), 1); r[k + "_az"] = round(float(tab[k][1][i]), 1)
        r["sun_LOP"] = f"{(r['Sun_az'] + 90) % 180:05.1f}/{(r['Sun_az'] + 90) % 180 + 180:05.1f}"
        d = abs(r["Sun_az"] - r["Moon_az"]) % 180; r["sun_moon_cut_deg"] = round(min(d, 180 - d), 1)
        rows.append(r)
    # sunrise: upper limb on the visible horizon = altitude of centre -(34' refraction + 16' semidiameter + dip)
    fine = np.arange(17.0, 18.5, 1 / 240.0); tf = ts.utc(1937, 7, 2, 0, fine * 60.0)
    salt, saz = altaz(sun, lat, lon, tf)
    rise = {}
    for ft in (0, 1000, 8000, 10000):
        dip = 0.97 * np.sqrt(ft) / 60.0                      # degrees (dip in arc-min = 0.97 sqrt(height in ft))
        i = int(np.argmax(salt > -(34 + 16) / 60.0 - dip))
        rise[f"{ft}ft"] = dict(gmt_h=round(float(fine[i]), 3), gmt=f"{int(fine[i]):02d}:{int((fine[i] % 1) * 60):02d}", sun_az=round(float(saz[i]), 2))
    # when is the sun's azimuth 067 (LOP 157/337)?
    t67 = ts.utc(1937, 7, 2, 0, np.arange(17.0, 21.5, 1 / 60.0) * 60.0); a67, z67 = altaz(sun, lat, lon, t67)
    hh = np.arange(17.0, 21.5, 1 / 60.0)
    ok = (np.abs(z67 - 67.0) < 0.5) & (a67 > -1.5)
    from skyfield import almanac
    phase = almanac.moon_phase(eph, ts.utc(1937, 7, 2, 18)).degrees
    frac = (1 - np.cos(np.radians(phase))) / 2
    out = dict(place="Howland", sunrise=rise, sun_az_within_half_deg_of_067=dict(from_gmt_h=round(float(hh[ok].min()), 2), to_gmt_h=round(float(hh[ok].max()), 2)),
               sun_az_at=dict((f"{h:.2f}", round(float(np.interp(h, hh, z67)), 1)) for h in (17.75, 18.0, 18.5, 19.2, 19.5, 20.22, 21.0)),
               moon=dict(phase_angle_deg=round(float(phase), 1), illuminated_fraction=round(float(frac), 2)), table=rows)
    json.dump(out, open(os.path.join(O, "celestial.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "table"}, indent=1))
    print("gmt   Sun alt/az    LOP          Moon alt/az   cut   Venus alt/az  Jupiter alt/az  Saturn alt/az")
    for r in rows:
        print(f"{r['gmt']}  {r['Sun_alt']:6.1f} {r['Sun_az']:6.1f}  {r['sun_LOP']}  {r['Moon_alt']:6.1f} {r['Moon_az']:6.1f} {r['sun_moon_cut_deg']:5.1f}  {r['Venus_alt']:6.1f} {r['Venus_az']:6.1f}  {r['Jupiter_alt']:6.1f} {r['Jupiter_az']:6.1f}  {r['Saturn_alt']:6.1f} {r['Saturn_az']:6.1f}")

if __name__ == "__main__":
    main()
