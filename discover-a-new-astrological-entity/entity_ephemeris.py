"""Ephemeris of the resonance-held entities in astrologers' terms.

Integrates (nbody.py model) Neptune with 1996 TP66, 2013 MR18, Huya, (82075) 2000 YW134, Gonggong
and Pluto from -1000 to 3000 and lists every Neptune conjunction with its
date, J2000 heliocentric longitude and tropical longitude of date (IAU 2006
general precession), in sign/degree notation. Heliocentric; the geocentric
conjunction differs by at most a couple of degrees and a few months at
these distances.
Writes out/entity_ephemeris.csv.
"""
import csv, json, os
import numpy as np
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
B = {"15875": "Neptune-1996 TP66 point", "689790": "Neptune-2013 MR18 point", "38628": "Neptune-Huya point", "82075": "2000 YW134 five-point figure", "225088": "Gonggong seven-point fan",
     "Pluto": "Neptune-Pluto point"}
SIGNS = ["Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo", "Libra", "Scorpio", "Sagittarius", "Capricorn",
         "Aquarius", "Pisces"]


def prec(jd):
    T = (jd - 2451545.0) / 36525
    return (5028.796195 * T + 1.1054348 * T**2 + 0.00007964 * T**3) / 3600


def zod(l):
    return f"{int(l % 30):2d}°{int(round((l % 1) * 60)) % 60:02d}' {SIGNS[int(l // 30) % 12]}"


st = nbody.init_states(); st.update(json.load(open(os.path.join(HERE, "data", "tno_states.json"))))
s2 = {k: st[k] for k in nbody.MASSIVE}
for k in B:
    s2[k] = st[k]
nbody.TEST = {k: None for k in B}
tf, lf, names = nbody.integrate(s2, 1001, 20.0, 1)
tb, lb, _ = nbody.integrate(s2, -3001, 20.0, 1)
t = np.concatenate([tb[::-1], tf]); lon = np.concatenate([lb[::-1], lf])
iN = names.index("Neptune")
rows = []
for k, label in B.items():
    j = names.index(k)
    d = nbody.wrap(lon[:, iN] - lon[:, j])
    i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
    f = d[i] / (d[i] - d[i + 1])
    tc = t[i] + f * (t[i + 1] - t[i])
    L = (lon[i, j] + f * nbody.wrap(lon[i + 1, j] - lon[i, j])) % 360
    for a, b in zip(tc, L):
        y = 2000 + (a - 2451545) / 365.25
        trop = (b + prec(a)) % 360
        rows.append((label, f"{y:.1f}", f"{b:.2f}", f"{trop:.2f}", zod(trop)))
rows.sort(key=lambda r: (r[0], float(r[1])))
with open(os.path.join(HERE, "out", "entity_ephemeris.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["entity", "year", "lon_J2000_helio", "lon_tropical_of_date", "tropical"]); w.writerows(rows)
for r in rows:
    if 1500 < float(r[1]) < 2700:
        print(f"{r[0]:30s} {r[1]:>7s}  {r[4]}")
