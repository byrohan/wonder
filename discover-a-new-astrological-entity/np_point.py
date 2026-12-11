"""The Neptune-Pluto conjunction point over ~16,000 years (JPL Horizons, DE441).

Pluto is locked in a 3:2 mean-motion resonance with Neptune, so their
conjunctions always happen with Pluto far from perihelion. The conjunction
longitude therefore cannot wander freely: it librates. This script fetches
heliocentric ecliptic-J2000 vectors of the Neptune and Pluto barycentres
(-8000 to +8000, 73-day step, two Horizons requests, cached in data/), finds
every conjunction, and reports the J2000 and tropical (of-date, IAU 2006
general precession polynomial) longitudes, so the point's range over the
whole span can be compared with a coincidental figure like the 13-gon.
Writes out/neptune_pluto_conjunctions.csv.
"""
import csv, os, ssl, urllib.parse, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
JD0, JD1 = 2451545.0 - 10000 * 365.25, 2451545.0 + 6000 * 365.25  # about -8000 .. +8000


def ctx():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def fetch(cmd, tag):
    path = os.path.join(HERE, "data", f"horizons_long_{tag}.txt")
    if not os.path.exists(path):
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
                 CENTER="'500@10'", START_TIME=f"'JD {JD0}'", STOP_TIME=f"'JD {JD1}'", STEP_SIZE="'73d'",
                 VEC_TABLE="'1'", CSV_FORMAT="'YES'")
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)
        with urllib.request.urlopen(url, timeout=900, context=ctx()) as r:
            open(path, "wb").write(r.read())
    txt = open(path).read()
    if "$$SOE" not in txt:
        raise SystemExit(txt[:800])
    rows = [p.split(",") for p in txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
    a = np.array([[float(p[0]), float(p[2]), float(p[3])] for p in rows])
    return a[:, 0], np.degrees(np.arctan2(a[:, 2], a[:, 1])) % 360


def wrap(x):
    return (np.asarray(x) + 180) % 360 - 180


def precession(jd):
    """General precession in longitude since J2000, degrees (IAU 2006, Capitaine et al. 2003 p_A)."""
    T = (jd - 2451545.0) / 36525
    arcsec = 5028.796195 * T + 1.1054348 * T**2 + 0.00007964 * T**3 - 0.000023857 * T**4 - 0.0000000383 * T**5
    return arcsec / 3600


jd, ln = fetch("8", "Neptune")
jd2, lp = fetch("9", "Pluto")
assert np.allclose(jd, jd2)
d = wrap(ln - lp)
i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
f = d[i] / (d[i] - d[i + 1])
t = jd[i] + f * (jd[i + 1] - jd[i])
L = (lp[i] + f * wrap(lp[i + 1] - lp[i])) % 360
year = 2000 + (t - 2451545.0) / 365.25
trop = (L + precession(t)) % 360
with open(os.path.join(HERE, "out", "neptune_pluto_conjunctions.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["year", "jd_tdb", "lon_J2000_deg", "lon_tropical_of_date_deg"])
    for y, tj, a, b in zip(year, t, L, trop):
        w.writerow([f"{y:.1f}", f"{tj:.2f}", f"{a:.3f}", f"{b:.3f}"])
c = np.degrees(np.angle(np.exp(1j * np.radians(L)).mean()))
dev = wrap(L - c)
print(f"{len(t)} Neptune-Pluto conjunctions, {year[0]:.0f} .. {year[-1]:.0f}")
print(f"J2000 (star-fixed) longitude: centre {c % 360:.1f} deg, range {dev.min():+.1f} .. {dev.max():+.1f} deg")
print(f"step between successive conjunctions: mean {np.mean(wrap(np.diff(L))):+.2f}, max |step| {np.max(np.abs(wrap(np.diff(L)))):.2f} deg")
print(f"tropical (of date) longitude moves {np.unwrap(np.radians(trop))[-1] * 0 + (np.degrees(np.unwrap(np.radians(trop)))[-1] - np.degrees(np.unwrap(np.radians(trop)))[0]):+.1f} deg over the span")
for y, a, b in list(zip(year, L, trop))[::4]:
    print(f"  {y:8.0f}  J2000 {a:7.2f}  tropical {b:7.2f}")
