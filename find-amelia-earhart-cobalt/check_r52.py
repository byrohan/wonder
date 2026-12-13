#!/usr/bin/env python3
"""Own-code re-run of R52 (Pink): within 100 nm of Howland, how old must a sun line be at 2013 GMT if
'157' is allowed a tolerance? Line azimuth = Sun azimuth + 90. Thresholds: rounding to the degree
(Sun azimuth >= 66.5), then 1, 2 and 3 degrees of tolerance (>= 66, 65, 64). skyfield, DE421, WGS84."""
import os
import numpy as np
from skyfield.api import Loader, wgs84
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); load = Loader(os.path.join(H, "data")); ts = load.timescale(); eph = load("de421.bsp")
earth, sun = eph["earth"], eph["sun"]; HOW = (0.8067, -176.6167); g = Geod(ellps="WGS84")
b = np.arange(0, 360, 5.0); lon, lat, _ = g.fwd(np.full(len(b), HOW[1]), np.full(len(b), HOW[0]), b, np.full(len(b), 100 * 1852.0))
pts = [wgs84.latlon(la, lo) for la, lo in zip(lat, lon)] + [wgs84.latlon(*HOW)]
def max_az(minute):
    t = ts.utc(1937, 7, 2, 0, minute); return max(float((earth + p).at(t).observe(sun).apparent().altaz()[1].degrees) for p in pts)
print("largest Sun azimuth within 100 nm at 2013 GMT: %.2f (line %.2f)" % (max_az(1213.0), max_az(1213.0) + 90))
for name, thr in (("rounded to the degree", 66.5), ("1 deg", 66.0), ("2 deg", 65.0), ("3 deg", 64.0)):
    lo_, hi_ = 1080.0, 1213.0                                  # azimuth falls with time: bisect for the last time it is >= thr
    for _ in range(30):
        mid = (lo_ + hi_) / 2
        if max_az(mid) >= thr: lo_ = mid
        else: hi_ = mid
    print("%s: last at %02d%04.1f GMT, age at 2013 GMT %.1f min" % (name, int(lo_ // 60), lo_ % 60, 1213.0 - lo_))
