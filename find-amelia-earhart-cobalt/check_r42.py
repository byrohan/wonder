#!/usr/bin/env python3
"""Own-code re-run of R42 and R43 (Sky): how far from Howland must a navigator's reference point be for
the Sun's azimuth to round to 67 deg (a 157/337 line) at 2013 GMT, and until when is that azimuth
available within a given distance of Howland? Uses skyfield with DE421 and no refraction (R42/R43 used
JPL Horizons DE441). Run celestial.py once first (it downloads de421.bsp)."""
import os
import numpy as np
from skyfield.api import Loader, wgs84
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); load = Loader(os.path.join(H, "data")); ts = load.timescale(); eph = load("de421.bsp")
earth, sun = eph["earth"], eph["sun"]; HOW = (0.8067, -176.6167); g = Geod(ellps="WGS84")
def az(lat, lon, t):
    return float((earth + wgs84.latlon(lat, lon)).at(t).observe(sun).apparent().altaz()[1].degrees)
def max_az(radius_nm, t, n=72):
    if radius_nm == 0: return az(*HOW, t), HOW
    b = np.arange(0, 360, 360 / n); lon, lat, _ = g.fwd(np.full(n, HOW[1]), np.full(n, HOW[0]), b, np.full(n, radius_nm * 1852.0))
    a = [az(la, lo, t) for la, lo in zip(lat, lon)]; i = int(np.argmax(a)); return a[i], (float(lat[i]), float(lon[i]))
t = ts.utc(1937, 7, 2, 20, 13)
print("Sun azimuth at Howland 2013 GMT: %.3f" % az(*HOW, t))
for r in (200, 250, 300): print("max azimuth within %d nm: %.3f" % (r, max_az(r, t)[0]))
lo_, hi_ = 300.0, 450.0
for _ in range(18):
    mid = (lo_ + hi_) / 2
    if max_az(mid, t)[0] >= 66.5: hi_ = mid
    else: lo_ = mid
print("smallest distance giving 66.5 deg at 2013 GMT: %.1f nm, at %s" % (hi_, tuple(round(x, 3) for x in max_az(hi_, t)[1])))
for r in (0, 50, 100, 200, 250, 300):
    last = None
    for m in range(18 * 60 + 30, 20 * 60 + 20):
        if max_az(r, ts.utc(1937, 7, 2, m // 60, m % 60), n=36)[0] >= 66.5: last = m
    print("within %3d nm of Howland the azimuth last reaches 66.5 deg at %02d%02d GMT" % (r, last // 60, last % 60))
