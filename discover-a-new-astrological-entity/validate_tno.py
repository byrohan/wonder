"""Check the own N-body model against JPL Horizons for TNOs (Horizons serves
small bodies only from 1599 to ~2500, so this covers the window where both exist).
Compares heliocentric ecliptic-J2000 longitudes at 1600-01-01 and 2500-01-01."""
import json, os, urllib.parse
import numpy as np
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
BODIES = {"38628": "Huya", "82075": "2000 YW134", "225088": "Gonggong", "90482": "Orcus"}
JDS = {"1600-01-01": 2305447.5, "2500-01-01": 2634166.5}


def horizons_lon(num, jd):
    q = dict(format="text", COMMAND=f"'{num};'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
             CENTER="'500@10'", TLIST=f"'{jd}'", VEC_TABLE="'1'", CSV_FORMAT="'YES'", OUT_UNITS="'AU-D'")
    txt = nbody.urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q),
                                       timeout=120, context=nbody.ctx()).read().decode()
    p = [x.strip() for x in txt.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
    return np.degrees(np.arctan2(float(p[3]), float(p[2]))) % 360


st = nbody.init_states()
st.update(json.load(open(os.path.join(HERE, "data", "tno_states.json"))))
s2 = {k: st[k] for k in nbody.MASSIVE}
for k in BODIES:
    s2[k] = st[k]
nbody.TEST = {k: None for k in BODIES}
tf, lf, names = nbody.integrate(s2, 501, 20.0, 1)
tb, lb, _ = nbody.integrate(s2, -401, 20.0, 1)
for k, nm in BODIES.items():
    j = names.index(k)
    for lab, jd in JDS.items():
        t, l = (tf, lf) if jd > 2451545 else (tb, lb)
        i = np.argmin(np.abs(t - jd))
        # linear interpolation between the two nearest samples
        i2 = i + 1 if t[i] < jd else i - 1
        own = (l[i, j] + (jd - t[i]) / (t[i2] - t[i]) * nbody.wrap(l[i2, j] - l[i, j])) % 360
        hz = horizons_lon(k, jd)
        print(f"{nm:11s} {lab}: own {own:8.3f}  Horizons {hz:8.3f}  diff {nbody.wrap(own - hz):+.3f} deg")
