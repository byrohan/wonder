"""Own N-body integration (no ephemeris file) to find which Neptune-TNO
conjunction points are held by resonance.

Massive bodies: Sun (carrying the mass of Mercury-Mars and the Moon),
Jupiter, Saturn, Uranus, Neptune. Test particles (massless): Pluto and the
trans-Neptunian objects astrologers use. Initial barycentric J2000-ecliptic
states at JD 2451545.0 TDB come from JPL Horizons (one tiny request per body,
cached in data/nbody_init.json). Kick-drift-kick leapfrog, 20-day step,
integrated 20,000 years forward and backward. Every 40 days the heliocentric
longitudes of Neptune and each test body are stored; conjunctions with
Neptune are located by sign change.

Output: out/nbody_conjunctions.csv and a summary of the arc (J2000) each
body's conjunction points occupy. Resonant bodies stay in a limited arc;
non-resonant ones sweep the zodiac.
"""
import csv, json, os, ssl, sys, urllib.parse, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
K2 = 2.959122082855911e-4  # Gauss constant^2, AU^3 / day^2 per solar mass
MASSIVE = {"Sun": ("10", 1.0 + 1 / 6023600 + 1 / 408523.7 + 1 / 328900.56 + 1 / 3098708.0),
           "Jupiter": ("5", 1 / 1047.3486), "Saturn": ("6", 1 / 3497.898),
           "Uranus": ("7", 1 / 22902.98), "Neptune": ("8", 1 / 19412.24)}
TEST = {"Pluto": "9", "Orcus": "90482;", "Ixion": "28978;", "Huya": "38628;", "Gonggong": "225088;",
        "Haumea": "136108;", "Makemake": "136472;", "Quaoar": "50000;", "Eris": "136199;", "Sedna": "90377;"}


def ctx():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def init_states():
    path = os.path.join(HERE, "data", "nbody_init.json")
    if os.path.exists(path):
        return json.load(open(path))
    out = {}
    for name, cmd in [(k, v[0]) for k, v in MASSIVE.items()] + list(TEST.items()):
        q = dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
                 CENTER="'500@0'", TLIST="'2451545.0'", VEC_TABLE="'2'", CSV_FORMAT="'YES'", OUT_UNITS="'AU-D'")
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)
        txt = urllib.request.urlopen(url, timeout=120, context=ctx()).read().decode()
        p = [x.strip() for x in txt.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
        out[name] = [float(x) for x in p[2:8]]
    json.dump(out, open(path, "w"), indent=1)
    return out


def integrate(st, years, h, every):
    names_m = list(MASSIVE)
    names_t = list(TEST)
    mu = np.array([MASSIVE[n][1] for n in names_m]) * K2
    x = np.array([st[n][:3] for n in names_m + names_t])
    v = np.array([st[n][3:] for n in names_m + names_t])
    nm = len(names_m)

    def acc(x):
        d = x[:, None, :] - x[None, :nm, :]            # (N, nm, 3)
        r3 = np.sum(d * d, axis=2) ** 1.5
        r3[np.arange(nm), np.arange(nm)] = np.inf      # no self-force
        return -np.einsum("ij,ijk->ik", mu[None, :] / r3, d)

    nsteps = int(abs(years) * 365.25 / h)
    hh = h if years > 0 else -h
    a = acc(x)
    ts, lons = [], []
    for s in range(nsteps):
        v += 0.5 * hh * a
        x += hh * v
        a = acc(x)
        v += 0.5 * hh * a
        if s % every == 0:
            rel = x - x[0]  # heliocentric
            ts.append(2451545.0 + (s + 1) * hh)
            lons.append(np.degrees(np.arctan2(rel[:, 1], rel[:, 0])) % 360)
    return np.array(ts), np.array(lons), names_m + names_t


def wrap(z):
    return (np.asarray(z) + 180) % 360 - 180


def main():
    years = float(sys.argv[1]) if len(sys.argv) > 1 else 20000
    h = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
    st = init_states()
    tf, lf, names = integrate(st, years, h, int(40 / h))
    tb, lb, _ = integrate(st, -years, h, int(40 / h))
    t = np.concatenate([tb[::-1], tf])
    lon = np.concatenate([lb[::-1], lf])
    iN = names.index("Neptune")
    rows = []
    print(f"{'body':9s} {'conj':>4s} {'m':>2s} {'arc/pt':>9s} {'first pt':>7s}  verdict (J2000 ecliptic, arc of each folded cluster)")
    for j, n in enumerate(names):
        if n in MASSIVE:
            continue
        d = wrap(lon[:, iN] - lon[:, j])
        i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
        f = d[i] / (d[i] - d[i + 1])
        tc = t[i] + f * (t[i + 1] - t[i])
        L = (lon[i, j] + f * wrap(lon[i + 1, j] - lon[i, j])) % 360
        for a_, b_ in zip(tc, L):
            rows.append((n, f"{2000 + (a_ - 2451545) / 365.25:.1f}", f"{b_:.3f}"))
        # a p:q resonance clusters conjunctions at m = p - q evenly spaced points:
        # fold the longitudes m times and measure the arc of the folded cluster
        best = None
        for m in range(1, 8):
            ang = np.radians(m * L)
            c = np.angle(np.exp(1j * ang).mean())
            dev = np.degrees(wrap(np.degrees(ang - c))) / m if False else wrap(m * L - np.degrees(c)) / m
            arc = dev.max() - dev.min()
            if best is None or arc * m < best[1] * best[0] - 1e-9:  # compare as a fraction of the spacing 360/m
                best = (m, arc, (np.degrees(c) / m) % (360 / m))
        m, arc, c = best
        verdict = (f"held at {m} point(s)" if arc < 0.5 * 360 / m else "sweeps zodiac") + f"  (arc = {arc * m / 3.6:.0f}% of spacing)"
        print(f"{n:9s} {len(L):4d} {m:2d} {arc:9.1f} {c:7.1f}  {verdict}")
    with open(os.path.join(HERE, "out", "nbody_conjunctions.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["body", "year", "lon_J2000_deg"]); w.writerows(rows)


if __name__ == "__main__":
    main()


def tno_states(keys=()):
    """Barycentric J2000-ecliptic states at JD 2451545.0 for SBDB-numbered bodies,
    cached in data/tno_states.json; any missing key is fetched from Horizons."""
    import time
    path = os.path.join(HERE, "data", "tno_states.json")
    st = json.load(open(path)) if os.path.exists(path) else {}
    for k in keys:
        if k in st or k in MASSIVE or k in TEST:
            continue
        cmd = f"'{k};'" if k.isdigit() else f"'DES={k};'"
        q = dict(format="text", COMMAND=cmd, OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
                 CENTER="'500@0'", TLIST="'2451545.0'", VEC_TABLE="'2'", CSV_FORMAT="'YES'", OUT_UNITS="'AU-D'")
        txt = urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q),
                                     timeout=120, context=ctx()).read().decode()
        p = [x.strip() for x in txt.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
        st[k] = [float(x) for x in p[2:8]]
        json.dump(st, open(path, "w"))
        time.sleep(0.5)
    return st
