#!/usr/bin/env python3
"""Own-code re-run of R37 (Sky): a bound with no simulation. If the aircraft was within 12 nm of a ship
at 1030 GMT, how fast must it then fly to reach the nearest point of the 157/337 line through Howland?
Uses pyproj (sphere of the usual 3440.07 nm radius, then WGS84) and a numerical closest-point search."""
import numpy as np
from pyproj import Geod
LAE = (-6.7317, 146.9967); P = (-4.55, 159 + 7/60); HOW = (0.8067, -176.6167); SHIPS = {"Ontario": (-2.98, 165.38), "steamer": (-1.67, 167.28)}
for name, g in (("sphere", Geod(a=3440.07*1852, b=3440.07*1852)), ("WGS84", Geod(ellps="WGS84"))):
    d = lambda a, b: g.inv(a[1], a[0], b[1], b[0])[2] / 1852
    s = np.linspace(-1500, 1500, 300001)                                   # points along the line, nm from Howland (+ toward 157)
    lon, lat, _ = g.fwd(np.full_like(s, HOW[1]), np.full_like(s, HOW[0]), np.where(s >= 0, 157.0, 337.0), np.abs(s) * 1852)
    for ship, p in SHIPS.items():
        perp = (g.inv(lon, lat, np.full_like(s, p[1]), np.full_like(s, p[0]))[2] / 1852).min()
        prior = d(LAE, P) + d(P, p); v0 = (prior + 12 + 30) / 10.5; need = perp - 12
        print(f"{name} {ship}: perpendicular {perp:.2f} nm; path Lae-0718 point-ship {prior:.2f}; prior ground speed <= {v0:.2f} kt; "
              f"needed after 1030: by 1918 {need/8.8:.2f} (+{need/8.8-v0:.2f}), by 1912 {need/8.7:.2f} (+{need/8.7-v0:.2f}), by 2013 {need/(20+13/60-10.5):.2f} kt; "
              f"excess path needed without speeding up: {10.5*need/8.8-prior-12:.2f} / {10.5*need/8.7-prior-12:.2f} nm")
