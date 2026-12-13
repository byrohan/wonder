#!/usr/bin/env python3
"""Own-code re-runs of four results by agent Vermilion (none of their code is used):
 R13  WGS84 version of the three-bearing test on the 157-degree line (here: pyproj/GeographicLib geodesics)
 R14  viewing geometry of USS Ontario and ICOADS ship 379140 from the direct track after the 0718 position
 R17  speed arithmetic for the 'third mate' 1030 box of the Nauru steamer
 R21  the stray ICOADS report JP015956 near Howland on 8 July (needs data/ from fetch_icoads.py)
"""
import os, gzip
import numpy as np
from pyproj import Geod
from common import gc_dist, gc_bearing, gc_dest, P0718_DM, R_NM

G = Geod(ellps="WGS84"); NMI = 1852.0
HOW = (0.81, -176.62); WAKE = (19.291, 166.618); MOKAPU = (21.455833, -157.762222)

def r13():
    def brg_from(st, s):          # azimuth from station to the point s nmi down the 157 line from Howland
        lon, lat, _ = G.fwd(HOW[1], HOW[0], 157.0, s * NMI)
        return G.inv(st[1], st[0], lon, lat)[0] % 360
    def solve(st, want, lo=100.0, hi=700.0):
        f = lambda s: brg_from(st, s) - want
        for _ in range(60):
            mid = (lo + hi) / 2
            if f(lo) * f(mid) <= 0: hi = mid
            else: lo = mid
        return mid
    print("R13  Wake 141 edge at %.3f nmi, Mokapu 210 edge at %.3f nmi -> gap %.3f nmi" % (solve(WAKE, 141), solve(MOKAPU, 210), solve(WAKE, 141) - solve(MOKAPU, 210)))
    print("     Wake 139 edge at %.3f nmi, Mokapu 208 edge at %.3f nmi" % (solve(WAKE, 139), solve(MOKAPU, 208)))
    print("     direction of change with distance: Wake %+.4f, Mokapu %+.4f deg per nmi" % (brg_from(WAKE, 501) - brg_from(WAKE, 500), brg_from(MOKAPU, 501) - brg_from(MOKAPU, 500)))

def r14():
    fix = (-4.55, 159 + 7 / 60); how = (0.81, 183.38)
    h = np.degrees(np.arccos(R_NM / (R_NM + 8000 * 0.3048 / 1852))) * 60 * (R_NM / 3437.75)   # geometric horizon, nmi
    trk = float(gc_bearing(*fix, *how))
    for name, p in (("Ontario", (-2.98417, 165.38658)), ("379140", (-1.67097, 167.27521))):
        d = float(gc_dist(*fix, *p)); b = np.radians(float(gc_bearing(*fix, *p)) - trk)
        y = np.degrees(np.arcsin(np.sin(d / R_NM) * np.sin(b))) * 60 * (R_NM / 3437.75)          # cross-track, nmi (sign: + right)
        x = np.degrees(np.arctan2(np.sin(d / R_NM) * np.cos(b), np.cos(d / R_NM))) * 60 * (R_NM / 3437.75)   # along-track to abeam point
        reach = R_NM * np.arccos(np.cos(h / R_NM) / np.cos(abs(y) / R_NM))                      # along-track half-width inside the horizon
        print("R14  %-8s off track %.2f nmi; horizon %.2f nmi; in forward half and inside horizon for mean ground speed %.2f - %.2f kt; never nearer the nose than %.2f deg"
              % (name, abs(y), h, (x - reach) / 3.2, x / 3.2, np.degrees(np.arcsin(np.sin(abs(y) / R_NM) / np.sin(h / R_NM)))))

def r17():
    A = (-(3 + 20 / 60), 167.8); B = (-(2 + 20 / 60), 167 + 10 / 60); N = (-32 / 60, 166 + 55 / 60)
    dAB, dBN = float(gc_dist(*A, *B)), float(gc_dist(*B, *N)); r = np.sqrt(125.0)
    v = (dAB + r) / 10.5
    print("R17  00Z position to box centre %.2f nmi; centre to Nauru %.2f nmi; net speed to 1030 at most %.2f kt" % (dAB, dBN, v))
    for t in (19.0, 20.0):
        u = (dBN - r - 3) / (t - 10.5); print("     within 3 nmi of Nauru by %04.1f GMT needs at least %.2f kt afterwards (change %+.2f)" % (t, u, u - v))
    print("     speed over the six hours before 00Z: %.2f kt" % (float(gc_dist(-(4 + 17 / 60), 168.1, *A)) / 6))

def r21():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "IMMA1_R3.1.0_1937-07.gz")
    if not os.path.exists(path): print("R21  skipped: run fetch_icoads.py first"); return
    pos = {}; best = []
    with gzip.open(path, "rt", encoding="latin-1") as f:
        for line in f:
            try: day = int(line[6:8]); hr = line[8:12].strip(); lat = int(line[12:17]) / 100; lon = int(line[17:23]) / 100 % 360
            except ValueError: continue
            if not 2 <= day <= 9: continue
            d = min(float(gc_dist(lat, lon, 0.81, 183.38)), float(gc_dist(lat, lon, -14 / 3, 185 + 28 / 60)))
            best.append((d, day, hr, lat, lon, line[34:43].strip(), line[108:].rstrip()[-12:]))
            if line[34:43].strip() == "JP015956": pos[(day, hr)] = (lat, lon)
    best.sort()
    print("R21  nearest raw reports to Howland/Gardner, 2-9 July:", [(round(b[0], 2),) + b[1:6] for b in best[:2]], "| tail of nearest record:", best[0][6])
    k = sorted(pos)
    for a, b in zip(k[:-1], k[1:]):
        if b[0] - a[0] == 1 and a[1] == b[1]:
            print("     JP015956 day %d -> %d: %s -> %s needs %.2f kt" % (a[0], b[0], pos[a], pos[b], float(gc_dist(*pos[a], *pos[b])) / 24))

if __name__ == "__main__":
    r13(); r14(); r17(); r21()
