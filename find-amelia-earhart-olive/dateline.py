#!/usr/bin/env python3
"""The "date line theory", computed: what an almanac entered for the wrong day does to each kind of sight.

The theory holds that the navigator used the wrong calendar day after crossing the date line and so placed
Howland about 60 nm from where it is.  A sextant sight gives a line of position at right angles to the body's
bearing; entering the almanac for the wrong day moves that line by the change in the body's computed height.
This script works that change out, at Howland on the morning of 2 July 1937, for the stars, the Sun, the Moon
and the planets, with the JPL DE421 ephemeris (skyfield).  It also gives the dates that were in use on board.

    python3 dateline.py        # writes out/dateline.json
"""
import json
import os

import numpy as np
from skyfield.api import Loader, Star, wgs84

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
HOWLAND = (0.8067, -176.6167)
STARS = {   # name: (right ascension hours, declination degrees), J2000; bright stars up before dawn that morning
    "Altair": (19.8464, 8.8683), "Fomalhaut": (22.9608, -29.6222), "Achernar": (1.6286, -57.2367),
    "Aldebaran": (4.5987, 16.5093), "Capella": (5.2782, 45.9980), "Deneb": (20.6905, 45.2803),
}


def main():
    load = Loader(os.path.join(H, "data", "eph"))
    ts = load.timescale()
    eph = load("de421.bsp")
    earth = eph["earth"]
    site = earth + wgs84.latlon(*HOWLAND)
    bodies = {"Sun": eph["sun"], "Moon": eph["moon"], "Venus": eph["venus"], "Jupiter": eph["jupiter barycenter"],
              "Saturn": eph["saturn barycenter"], "Mars": eph["mars"]}
    bodies.update({k: Star(ra_hours=ra, dec_degrees=dec) for k, (ra, dec) in STARS.items()})

    def at(body, day, h):
        alt, az, _ = site.at(ts.utc(1937, 7, day, int(h), int(round((h % 1) * 60)))).observe(body).apparent().altaz()
        return alt.degrees, az.degrees

    res = dict(place="Howland Island", ephemeris="JPL DE421", rows=[],
               note="shift = computed height with the wrong day's almanac less the right one, in minutes of arc = nautical miles the "
                    "line of position moves; positive means the line (and the navigator's believed position) moves away from the body")
    for name, b in bodies.items():
        for h in (16.5, 17.5, 18.0, 19.2, 20.22):
            alt, az = at(b, 2, h)
            if alt < 8 and name != "Sun":
                continue
            if name == "Sun" and alt < -1:
                continue
            if name in STARS and h > 17.6:      # stars are gone by sunrise (1751 GMT)
                continue
            before, after = (at(b, 1, h)[0] - alt) * 60, (at(b, 3, h)[0] - alt) * 60
            res["rows"].append(dict(body=name, gmt=h, height_deg=round(alt, 1), bearing_deg=round(az, 1),
                                    line_moves_nm_with_1_July=round(before, 1), line_moves_nm_with_3_July=round(after, 1)))
    # a fix from stars: every star's geographic position moves by the same angle in longitude, so the fix moves bodily
    t2, t1, t3 = ts.utc(1937, 7, 2, 17, 0), ts.utc(1937, 7, 1, 17, 0), ts.utc(1937, 7, 3, 17, 0)
    wrap = lambda x: (x + 180) % 360 - 180
    d1, d3 = wrap((t1.gast - t2.gast) * 15) * 60, wrap((t3.gast - t2.gast) * 15) * 60     # minutes of longitude, west positive
    k = np.cos(np.radians(HOWLAND[0]))
    res["star_fix"] = dict(
        with_1_July_fix_moves_nm=round(abs(d1) * k, 1), with_1_July_fix_moves="east" if d1 < 0 else "west",
        with_3_July_fix_moves_nm=round(abs(d3) * k, 1), with_3_July_fix_moves="east" if d3 < 0 else "west",
        reading="the aircraft is as far the other way from where the navigator believes it is: with 3 July it is east of his "
                "reckoning, with 1 July west of it")
    sun = [r for r in res["rows"] if r["body"] == "Sun"]
    res["sun_line"] = dict(largest_move_nm=max(max(abs(r["line_moves_nm_with_1_July"]), abs(r["line_moves_nm_with_3_July"])) for r in sun),
                           bearing_of_the_sun_at_sunrise=sun[0]["bearing_deg"])
    res["jump_at_the_first_sun_sight_nm"] = round(abs(d3) * k * abs(np.sin(np.radians(sun[0]["bearing_deg"]))), 1)
    res["dates_on_board"] = {
        "Greenwich (the almanac's own)": "2 July from take-off at 0000 to the last message at 2013",
        "Lae local (GMT+10)": "2 July to 1400 GMT, 3 July after",
        "Howland local (GMT-11.5, as the Itasca kept)": "1 July to 1130 GMT, 2 July after",
    }
    json.dump(res, open(os.path.join(O, "dateline.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
    for r in res["rows"]:
        print("%-10s %5.2f  height %5.1f  bearing %5.1f   1 July %+7.1f nm   3 July %+7.1f nm" % (
            r["body"], r["gmt"], r["height_deg"], r["bearing_deg"], r["line_moves_nm_with_1_July"], r["line_moves_nm_with_3_July"]))


if __name__ == "__main__":
    main()
