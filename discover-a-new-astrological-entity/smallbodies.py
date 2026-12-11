"""P4: conjunction figures between planets and the small bodies astrologers use.

Small bodies (Ceres, Pallas, Juno, Vesta, Chiron, Pholus, Eris) come from
JPL Horizons heliocentric vectors (ecliptic J2000, 5-day steps, 1700-2400),
one request per body, cached in data/. Planets come from DE440 in the same
frame. Conjunction longitudes are found by linear interpolation of the
longitude difference on the 5-day grid, refined with cubic interpolation of
each body's longitude. Drifts are converted to the tropical zodiac by adding
general precession (1.397 deg/century).

Prints the slowest-drifting regular figures and writes out/smallbody_figures.csv.
"""
import csv
import math
import ssl
import os
import urllib.parse
import urllib.request
from itertools import combinations

import numpy as np
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_J2000_frame

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
SMALL = {"Ceres": "1;", "Pallas": "2;", "Juno": "3;", "Vesta": "4;", "Chiron": "2060;",
         "Pholus": "5145;", "Eris": "136199;"}
PLANETS = {"Mercury": "mercury", "Venus": "venus", "Earth": "earth", "Mars": "mars barycenter",
           "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter", "Uranus": "uranus barycenter",
           "Neptune": "neptune barycenter", "Pluto": "pluto barycenter"}
START, STOP, STEP = "1700-01-01", "2400-01-01", "5d"
PREC = 1.397


def _ctx():
    # python.org builds on macOS ship without a CA bundle; use certifi's
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def fetch(name, cmd):
    path = os.path.join(HERE, "data", f"horizons_{name}.txt")
    if not os.path.exists(path):
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'",
                 EPHEM_TYPE="'VECTORS'", CENTER="'500@10'", START_TIME=f"'{START}'",
                 STOP_TIME=f"'{STOP}'", STEP_SIZE=f"'{STEP}'", VEC_TABLE="'1'", CSV_FORMAT="'YES'")
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)
        with urllib.request.urlopen(url, timeout=300, context=_ctx()) as r:
            open(path, "wb").write(r.read())
    txt = open(path).read()
    body = txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    jd, x, y = [], [], []
    for line in body:
        p = [s.strip() for s in line.split(",")]
        jd.append(float(p[0])); x.append(float(p[2])); y.append(float(p[3]))
    return np.array(jd), np.degrees(np.arctan2(y, x)) % 360


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def conj(jd, la, lb):
    d = wrap(la - lb)
    i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
    f = d[i] / (d[i] - d[i + 1])
    t = jd[i] + f * (jd[i + 1] - jd[i])
    # longitude of the slower body (b), unwrapped linear interpolation
    L = (lb[i] + f * wrap(lb[i + 1] - lb[i])) % 360
    return t, L


def measure(t, L, n):
    d = wrap(L[n:] - L[:-n])
    span = (t[n:] - t[:-n]) / 36525
    k = int(round(n * np.median(wrap(np.diff(L)) % 360) / 360)) % n if n > 1 else 0
    irr = []
    for i in range(0, len(L) - n + 1, max(1, (len(L) - n + 1) // 40)):
        v = np.sort(L[i:i + n])
        irr.append(np.max(np.abs(np.diff(np.concatenate([v, [v[0] + 360]])) - 360 / n)))
    return k, float(np.mean(d) / np.mean(span)) + PREC, float(np.std(d)), float(np.mean(irr)), float(np.mean(span) * 100)


def main():
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    lon, jd = {}, None
    for name, cmd in SMALL.items():
        jd_, l_ = fetch(name, cmd)
        if jd is None:
            jd = jd_
        assert len(jd_) == len(jd) and abs(jd_[0] - jd[0]) < 1e-6, name
        lon[name] = l_
    eph = load_file(os.path.join(HERE, "data", "de440.bsp"))
    ts = load.timescale(builtin=True)
    t = ts.tdb_jd(jd)
    for name, key in PLANETS.items():
        lon[name] = (eph[key] - eph["sun"]).at(t).frame_latlon(ecliptic_J2000_frame)[1].degrees % 360
    rows = []
    for a, b in combinations(list(PLANETS) + list(SMALL), 2):
        if a in PLANETS and b in PLANETS:
            continue
        # order so that b is the slower body (fewer revolutions)
        ra, rb = np.sum(np.abs(np.diff(np.unwrap(np.radians(lon[a]))))), np.sum(np.abs(np.diff(np.unwrap(np.radians(lon[b])))))
        if ra < rb:
            a, b = b, a
        tc, L = conj(jd, lon[a], lon[b])
        for n in range(2, 31):
            if len(tc) - n < 4:
                break
            k, drift, wob, irr, per = measure(tc, L, n)
            if math.gcd(n, k) != 1:
                continue
            rows.append(dict(pair=f"{a}-{b}", n=n, k=k, period_yr=round(per, 2), drift_tropical=round(drift, 3),
                             wobble=round(wob, 3), irregular=round(irr, 2), returns=len(tc) - n))
    with open(os.path.join(HERE, "out", "smallbody_figures.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    good = [r for r in rows if r["irregular"] < 0.25 * 360 / r["n"] and r["wobble"] < 0.1 * 360 / r["n"] and r["n"] <= 13]
    good.sort(key=lambda r: abs(r["drift_tropical"]))
    for r in good[:25]:
        print(r)


if __name__ == "__main__":
    main()
