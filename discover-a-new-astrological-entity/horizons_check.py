"""Independent check of the Jupiter-Neptune 13-gon with JPL Horizons (DE441),
without skyfield or the local .bsp files.

Fetches heliocentric ecliptic-J2000 vectors of Jupiter (599 -> barycenter 5)
and Neptune (8) from Horizons, 1551-2649, 5-day step (two requests, cached in
data/), finds conjunctions by sign change of the longitude difference with
linear interpolation, then reports the 13-step drift in the fixed J2000 frame
(+1.397 deg/century for the tropical zodiac) and compares vertex longitudes
with out/Jupiter-Neptune_helio_vertices.csv from longrun.py (ecliptic of date,
so the comparison subtracts precession from J2000 to each date).
"""
import csv
import os
import ssl
import urllib.parse
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)


def ctx():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def fetch(cmd, tag):
    path = os.path.join(HERE, "data", f"horizons_{tag}.txt")
    if not os.path.exists(path):
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
                 CENTER="'500@10'", START_TIME="'1551-01-01'", STOP_TIME="'2649-12-01'", STEP_SIZE="'5d'",
                 VEC_TABLE="'1'", CSV_FORMAT="'YES'")
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)
        with urllib.request.urlopen(url, timeout=600, context=ctx()) as r:
            open(path, "wb").write(r.read())
    body = open(path).read().split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    a = np.array([[float(p.split(",")[0]), float(p.split(",")[2]), float(p.split(",")[3])] for p in body])
    return a[:, 0], np.degrees(np.arctan2(a[:, 2], a[:, 1])) % 360


def wrap(x):
    return (np.asarray(x) + 180) % 360 - 180


jd, lj = fetch("5", "Jupiter_bary")
jd2, ln = fetch("8", "Neptune_bary")
assert np.allclose(jd, jd2)
d = wrap(lj - ln)
i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
f = d[i] / (d[i] - d[i + 1])
t = jd[i] + f * (jd[i + 1] - jd[i])
L = (ln[i] + f * wrap(ln[i + 1] - ln[i])) % 360
n = 13
dd = wrap(L[n:] - L[:-n])
span = (t[n:] - t[:-n]) / 36525
drift_j2000 = dd.mean() / span.mean()
print(f"Horizons/DE441: {len(t)} conjunctions, 13-step drift {drift_j2000:.3f} deg/century J2000 "
      f"-> {drift_j2000 + 1.397:.3f} tropical; wobble {dd.std():.3f} deg; period {span.mean() * 100:.2f} y")
# compare vertex longitudes with longrun.py (ecliptic of date) after converting J2000 -> of date
ref = list(csv.DictReader(open(os.path.join(HERE, "out", "Jupiter-Neptune_helio_vertices.csv"))))
m = min(len(ref), len(t))
L_date = (L[:m] + 1.397 * (t[:m] - 2451545.0) / 36525) % 360  # approx. general precession
diff = wrap(L_date - np.array([float(r["lon_deg"]) for r in ref[:m]]))
print(f"vertex longitudes vs DE440 run: max |diff| {np.abs(diff).max():.3f} deg over {m} conjunctions "
      f"(includes the approximate J2000->date conversion)")
