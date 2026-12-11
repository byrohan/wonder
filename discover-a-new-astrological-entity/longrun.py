"""Long-baseline (1550-2650, full DE440) and geocentric check of the top figures.

For each reference/candidate figure it finds the pair's conjunctions
heliocentrically and geocentrically (ecliptic of date). Geocentric
conjunctions of outer planets come in triples during retrograde loops; a
cluster of events closer than 400 days is replaced by its circular-mean
longitude and mean time. It then measures the {n/k} figure as figures.py
does and prints it, plus the sidereal (J2000-fixed) drift, which is the
tropical drift minus general precession (~1.397 deg/century).

Writes out/longrun.csv and out/<pair>_vertices.csv.
"""
import csv
import os
import sys

import numpy as np
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_frame

HERE = os.path.dirname(os.path.abspath(__file__))
EPH = os.path.join(HERE, "data", "de440.bsp")
B = {"Venus": "venus", "Earth": "earth", "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter",
     "Uranus": "uranus barycenter", "Neptune": "neptune barycenter"}
# (a, b, n, label) ; Venus-Earth uses heliocentric conj = geocentric inferior conjunction
FIGS = [("Venus", "Earth", 5, "Venus pentagram (reference, named)"),
        ("Jupiter", "Saturn", 3, "Great trigon (reference, named)"),
        ("Jupiter", "Uranus", 6, "Jupiter-Uranus hexagon ('grand sextile', described by astrologers)"),
        ("Jupiter", "Neptune", 13, "Jupiter-Neptune 13-gon (candidate)")]
PREC = 1.3970  # deg per Julian century, general precession in longitude


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def lons(eph, origin, name, t):
    if origin == "sun":
        pos = (eph[B[name]] - eph["sun"]).at(t)
    else:
        pos = (eph[B[name]] - eph["earth"]).at(t)
    return pos.frame_latlon(ecliptic_frame)[1].degrees


def events(eph, ts, a, b, origin, jd, step):
    t = ts.tt_jd(jd)
    d = wrap(lons(eph, origin, a, t) - lons(eph, origin, b, t))
    idx = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
    tj = jd[idx] + d[idx] / (d[idx] - d[idx + 1]) * step
    for _ in range(3):
        h = 0.01
        f0 = wrap(lons(eph, origin, a, ts.tt_jd(tj)) - lons(eph, origin, b, ts.tt_jd(tj)))
        f1 = wrap(lons(eph, origin, a, ts.tt_jd(tj + h)) - lons(eph, origin, b, ts.tt_jd(tj + h)))
        tj = tj - f0 * h / (f1 - f0)
    L = lons(eph, origin, b, ts.tt_jd(tj)) % 360
    if origin == "earth" and a != "Venus":
        # merge retrograde triples
        groups, cur = [], [0]
        for i in range(1, len(tj)):
            if tj[i] - tj[cur[-1]] < 400:
                cur.append(i)
            else:
                groups.append(cur)
                cur = [i]
        groups.append(cur)
        tj = np.array([tj[g].mean() for g in groups])
        L = np.array([np.degrees(np.angle(np.exp(1j * np.radians(L[g])).mean())) % 360 for g in groups])
    if a == "Venus" and origin == "earth":
        raise ValueError
    return tj, L


def measure(tj, L, n):
    d = wrap(L[n:] - L[:-n])
    span = (tj[n:] - tj[:-n]) / 36525
    drift = float(np.mean(d) / np.mean(span))
    k = int(round(n * np.median(wrap(np.diff(L)) % 360) / 360)) % n
    irr = []
    for i in range(len(L) - n + 1):
        v = np.sort(L[i:i + n])
        irr.append(np.max(np.abs(np.diff(np.concatenate([v, [v[0] + 360]])) - 360 / n)))
    # drift stability: fit drift separately in first and second half
    h = len(d) // 2
    d1 = float(np.mean(d[:h]) / np.mean(span[:h])) if h else drift
    d2 = float(np.mean(d[h:]) / np.mean(span[h:])) if h else drift
    return dict(k=k, drift=drift, drift_first_half=d1, drift_second_half=d2, wobble=float(np.std(d)),
                irregular=float(np.mean(irr)), returns=len(d), period=float(np.mean(span)) * 100)


def main():
    eph = load_file(EPH)
    ts = load.timescale(builtin=True)
    jd0, jd1 = ts.utc(1551, 1, 1).tt, ts.utc(2649, 12, 1).tt
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    rows = []
    for a, b, n, label in FIGS:
        for origin in ("sun", "earth"):
            if a == "Venus" and origin == "earth":
                continue  # heliocentric Venus-Earth conjunction IS the geocentric Venus-Sun conjunction
            step = 1.0 if a == "Venus" else 2.0
            jd = np.arange(jd0, jd1, step)
            tj, L = events(eph, ts, a, b, origin, jd, step)
            m = measure(tj, L, n)
            frame = "helio" if origin == "sun" else ("geo" if a != "Venus" else "")
            if a == "Venus":
                frame = "helio=geo"
            m.update(figure=label, pair=f"{a}-{b}", frame=frame, n=n, events=len(tj),
                     sidereal_drift=m["drift"] - PREC)
            rows.append(m)
            print(f"{label:70s} {frame:9s} {{{n}/{m['k']}}} events={len(tj):4d} P={m['period']:6.1f}y "
                  f"drift={m['drift']:7.2f}/c (1st half {m['drift_first_half']:6.2f}, 2nd {m['drift_second_half']:6.2f}) "
                  f"sidereal={m['sidereal_drift']:7.2f}/c wobble={m['wobble']:.2f} irregular={m['irregular']:.2f}",
                  flush=True)
            with open(os.path.join(HERE, "out", f"{a}-{b}_{frame}_vertices.csv"), "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["utc", "lon_deg", "vertex"])
                for i, (t_, l_) in enumerate(zip(tj, L)):
                    w.writerow([ts.tt_jd(t_).utc_strftime("%Y-%m-%d"), f"{l_:.3f}", i % n])
    with open(os.path.join(HERE, "out", "longrun.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
