#!/usr/bin/env python3
"""Own-code re-run of R61 (Pink): working back from 'arrived Nauru daybreak', how far from the direct
track must the aircraft have been to see the steamer within 12 nm at 1030 GMT? WGS84 geodesics (pyproj),
sunrise at Nauru from skyfield/DE421 (upper limb, 34' refraction). Run celestial.py first (ephemeris)."""
import os
import numpy as np
from pyproj import Geod
from skyfield.api import Loader, wgs84
from skyfield import almanac

H = os.path.dirname(os.path.abspath(__file__)); g = Geod(ellps="WGS84"); nm = lambda a, b: g.inv(a[1], a[0], b[1], b[0])[2] / 1852.0
P0 = (-(4 + 33 / 60), 159 + 7 / 60); HOW = (0.8067, -176.6167); NAURU = (-0.533, 166.917)
pts = g.npts(P0[1], P0[0], HOW[1], HOW[0], 200000)                       # about 0.008 nm spacing
lon = np.array([p[0] for p in pts]); lat = np.array([p[1] for p in pts])
d = g.inv(lon, lat, np.full(len(lon), NAURU[1]), np.full(len(lon), NAURU[0]))[2] / 1852.0
print("closest approach of the direct track to Nauru: %.2f nm" % d.min())
load = Loader(os.path.join(H, "data")); ts = load.timescale(); eph = load("de421.bsp")
t, y = almanac.find_discrete(ts.utc(1937, 7, 2, 12), ts.utc(1937, 7, 3, 0), almanac.sunrise_sunset(eph, wgs84.latlon(*NAURU)))
sr = [ti for ti, yi in zip(t, y) if yi][0].utc; h = sr.hour + sr.minute / 60 + sr.second / 3600
print("sunrise at Nauru: %02d%02d GMT 2 July" % (sr.hour, sr.minute))
for kt, arr, t0, rng in ((11, 3, 10.5, 12), (12, 5, 10.25, 12), (13, 3, 10.5, 20)):
    reach = kt * (h + (0.5 if kt == 12 else 0) - t0) + arr
    print("ship at <= %d kt, within %d nm of Nauru by sunrise%s, call at %.2f h: within %.2f nm of Nauru at the call; aircraft offset from the direct track for a %d nm sighting >= %.1f nm"
          % (kt, arr, " + 30 min" if kt == 12 else "", t0, reach, rng, d.min() - reach - rng))
LEX = (-(1 + 40 / 60), 166.75); R54 = (-1.5244, 167.1416)
print("Lexington report position to R54 position: %.2f nm" % nm(LEX, R54))
