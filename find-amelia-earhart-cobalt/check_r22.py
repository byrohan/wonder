#!/usr/bin/env python3
"""Own-code re-run of R22 (Vermilion): where the Nauru steamer sits relative to the ground track
from the 0718 position to Howland, inside the selection gate used by sighting_forward.py (E_S).
Uses pyproj on a sphere of the same radius and, separately, on WGS84. No data needed."""
import numpy as np
from pyproj import Geod
P = (-4.55, 159 + 7/60); H = (0.81, -176.62); S = (-1.67097, 167.27521)
for name, g in (("sphere R=3440.07 nm", Geod(a=3440.07*1852, b=3440.07*1852)), ("WGS84", Geod(ellps="WGS84"))):
    az_h, _, d_h = g.inv(P[1], P[0], H[1], H[0]); az_s, _, d_s = g.inv(P[1], P[0], S[1], S[0]); d_s /= 1852
    # foot of the perpendicular: scan along the track for the closest point
    xs = np.linspace(400, 620, 220001); lon, lat, _ = g.fwd(np.full_like(xs, P[1]), np.full_like(xs, P[0]), np.full_like(xs, az_h), xs*1852)
    _, _, d = g.inv(lon, lat, np.full_like(xs, S[1]), np.full_like(xs, S[0])); i = d.argmin(); along, across = xs[i], d[i]/1852
    print(name, "range %.2f  along %.2f  across %.2f  range-along %.2f" % (d_s, along, across, d_s-along))
    for gap in (35.0, 0.0):          # aircraft is `gap` nm short of the steamer's range from the 0718 position
        x = d_s - gap; lo, la, _ = g.fwd(P[1], P[0], az_h, x*1852); b, _, r = g.inv(lo, la, S[1], S[0]); c, _, _ = g.inv(lo, la, H[1], H[0])
        print("   gap %2.0f: steamer %.2f nm %s, %.2f deg off the ground track, range %.2f nm" % (gap, abs(along-x), "ahead" if along > x else "behind", abs((b-c+180) % 360-180), r/1852))
    # smallest gap at which the steamer is within 45 deg of the ground track
    gaps = np.linspace(0, 120, 12001); x = d_s - gaps; lo, la, _ = g.fwd(np.full_like(x, P[1]), np.full_like(x, P[0]), np.full_like(x, az_h), x*1852)
    b, _, _ = g.inv(lo, la, np.full_like(x, S[1]), np.full_like(x, S[0])); c, _, _ = g.inv(lo, la, np.full_like(x, H[1]), np.full_like(x, H[0]))
    off = np.abs((b-c+180) % 360-180); print("   45 degree minimum gap %.2f nm" % gaps[np.argmax(off <= 45)])
