"""Heliocentric conjunctions and oppositions of every planet pair from JPL DE440s.

Longitudes are heliocentric, geometric (no light time), ecliptic and equinox
of date, i.e. the tropical zodiac astrologers use. For a pair that includes
Earth, a heliocentric Earth-planet *opposition* is exactly a geocentric
Sun-planet conjunction, and its geocentric zodiac position is the planet's
heliocentric longitude.

Writes out/events.csv with one row per event.
"""
import csv
import os
import sys
from itertools import combinations

import numpy as np
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_frame

HERE = os.path.dirname(os.path.abspath(__file__))
EPH = os.path.join(HERE, "data", "de440s.bsp")

BODIES = {
    "Mercury": "mercury",
    "Venus": "venus",
    "Earth": "earth",
    "Mars": "mars barycenter",
    "Jupiter": "jupiter barycenter",
    "Saturn": "saturn barycenter",
    "Uranus": "uranus barycenter",
    "Neptune": "neptune barycenter",
    "Pluto": "pluto barycenter",
}

START, END = (1850, 1, 2), (2149, 12, 30)


def helio_lon(eph, sun, name, t):
    pos = (eph[BODIES[name]] - sun).at(t)
    lat, lon, _ = pos.frame_latlon(ecliptic_frame)
    return lon.degrees


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def main():
    eph = load_file(EPH)
    ts = load.timescale(builtin=True)
    sun = eph["sun"]
    step = 0.5  # days; fine enough for Mercury
    jd0 = ts.utc(*START).tt
    jd1 = ts.utc(*END).tt
    jd = np.arange(jd0, jd1, step)
    t = ts.tt_jd(jd)
    lon = {n: helio_lon(eph, sun, n, t) for n in BODIES}
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    rows = []
    for a, b in combinations(BODIES, 2):
        for kind, offset in (("conj", 0.0), ("opp", 180.0)):
            d = wrap(lon[a] - lon[b] - offset)
            # sign change through zero (not the +-180 wrap)
            idx = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
            if len(idx) == 0:
                continue
            frac = d[idx] / (d[idx] - d[idx + 1])
            tj = jd[idx] + frac * step
            # two Newton refinements with the true ephemeris
            for _ in range(2):
                h = 0.01
                tt = ts.tt_jd(tj)
                tp = ts.tt_jd(tj + h)
                f0 = wrap(helio_lon(eph, sun, a, tt) - helio_lon(eph, sun, b, tt) - offset)
                f1 = wrap(helio_lon(eph, sun, a, tp) - helio_lon(eph, sun, b, tp) - offset)
                tj = tj - f0 * h / (f1 - f0)
            tt = ts.tt_jd(tj)
            la = helio_lon(eph, sun, a, tt)
            lb = helio_lon(eph, sun, b, tt)
            resid = wrap(la - lb - offset)
            # position of the event: for Earth pairs report the geocentric
            # zodiac point (the planet's longitude); otherwise the common
            # heliocentric longitude (the outer body's longitude)
            L = lb % 360.0
            for j in range(len(tj)):
                rows.append((a, b, kind, f"{tj[j]:.5f}", tt[j].utc_strftime("%Y-%m-%d %H:%M"), f"{L[j]:.4f}", f"{resid[j]:.2e}"))
        print(a, b, sum(1 for r in rows if r[0] == a and r[1] == b), file=sys.stderr)
    with open(os.path.join(HERE, "out", "events.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["body_a", "body_b", "kind", "jd_tt", "utc", "lon_deg", "residual_deg"])
        w.writerows(rows)
    print(f"wrote {len(rows)} events", file=sys.stderr)


if __name__ == "__main__":
    main()
