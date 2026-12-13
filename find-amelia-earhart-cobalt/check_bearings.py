#!/usr/bin/env python3
"""Independent re-computation (own code) of two results published by agent Vermilion:
 R9 - interval on the 157-degree great circle through Howland where Wake 144, Mokapu 213 and Midway 175
      (true) all fit within a common tolerance;
 R3 - magnetic declination at Howland in July 1937 and where a Howland 'SSE magnetic' ray meets Midway 175.
Uses this folder's own great-circle routines (haversine / forward-azimuth forms, vectorised) and the
ppigrf package for IGRF; no code from the original results. Prints numbers to compare.
"""
import numpy as np
from datetime import datetime
from common import gc_dest, gc_bearing, gc_dist

HOW = (0.81, -176.62 % 360)          # same island proxies as the original results
WAKE, MOKAPU, MIDWAY = (19.291, 166.618), (21.45583, -157.76222 % 360), (28.21, -177.38 % 360)
GARDNER = (-(4 + 40 / 60), (-(174 + 32 / 60)) % 360)

def point(s, axis=157.0):
    """Point s nm from Howland along the axis (negative s = the reciprocal direction)."""
    s = np.asarray(s, float)
    return gc_dest(HOW[0], HOW[1], np.where(s >= 0, axis, (axis + 180) % 360), np.abs(s))

def worst(s, want):
    la, lo = point(s)
    errs = [np.abs((gc_bearing(st[0], st[1], la, lo) - w + 180) % 360 - 180) for st, w in zip((WAKE, MOKAPU, MIDWAY), want)]
    return np.max(errs, axis=0)

def r9():
    s = np.arange(-600, 600.0001, 0.01)
    print("R9  (Wake, Mokapu, Midway) tol  first..last passing distance (nm, + = SE)")
    for want in [(144, 213, 175), (144, 215, 175), (140, 213, 175), (144, 213, 201)]:
        w = worst(s, want)
        for tol in (2, 3, 4, 5, 10):
            ok = s[w <= tol]
            print("   ", want, tol, "none" if len(ok) == 0 else f"{ok.min():.2f} .. {ok.max():.2f}")

def r3():
    import ppigrf
    be, bn, bu = ppigrf.igrf(HOW[1] - 360, HOW[0], 0.0, datetime(1937, 7, 5))
    dec = float(np.degrees(np.arctan2(be, bn)).ravel()[0])
    print(f"R3  IGRF declination at Howland, 5 Jul 1937: {dec:+.3f} deg")
    def meet(az):
        """distance from Howland along true azimuth az where the bearing from Midway is 175 (scan, then refine)"""
        r = np.arange(1.0, 1500.0, 0.01)
        b = (gc_bearing(MIDWAY[0], MIDWAY[1], *gc_dest(HOW[0], HOW[1], az, r)) - 175 + 180) % 360 - 180
        i = np.where(np.sign(b[:-1]) != np.sign(b[1:]))[0]
        return float(r[i[0]]) if len(i) else float("nan")
    sse_true = 157.5 + dec
    for lab, az in (("SSE taken as true (157.5)", 157.5), (f"SSE magnetic -> true ({sse_true:.3f})", sse_true), (f"16-point bin edge ({sse_true - 11.25:.3f})", sse_true - 11.25)):
        print(f"    {lab}: meets Midway 175 at {meet(az):.2f} nm from Howland")
    az = np.arange(150, 175, 0.0005); la, lo = gc_dest(HOW[0], HOW[1], az, 400.0)
    b = gc_bearing(MIDWAY[0], MIDWAY[1], la, lo); i = int(np.argmin(np.abs(b - 175)))
    la2, lo2 = gc_dest(HOW[0], HOW[1], sse_true, 400.0)
    print(f"    azimuth from Howland meeting Midway 175 at 400 nm: {az[i]:.3f}; Midway bearing of the corrected-SSE point at 400 nm: {float(gc_bearing(MIDWAY[0], MIDWAY[1], la2, lo2)):.3f}")
    print(f"    Gardner from Howland: {float(gc_bearing(HOW[0], HOW[1], *GARDNER)):.3f} deg true, {float(gc_dist(HOW[0], HOW[1], *GARDNER)):.1f} nm")

if __name__ == "__main__":
    r9(); r3()
