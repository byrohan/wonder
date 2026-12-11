"""2026 ED138, the dwarf-planet candidate announced by the Rubin Observatory
(MPC, 27 Oct 2026), as an astrological body.

The script takes the JPL SBDB orbit plus its 6x6 covariance (orbit arc back
to 1937 precoveries), draws NCLONES clones, and integrates them with Jupiter-Neptune
(REBOUND WHFast, DE440 planets, model of survey_all.py) over -BACK..+FWD years
from the orbit epoch. For each pair ED138-planet it finds heliocentric
conjunctions and, for every vertex count n, the star figure traced by every
n-th conjunction: drift per century (J2000 and tropical = J2000 + 1.397 deg/c
precession), wobble about the linear trend, and the spread over clones.
Reference entity: the Venus pentagram, -28.74 deg/c tropical.
Usage: ed138.py [NCLONES=50] [BACK=500] [FWD=700]"""
import json, os, sys
import numpy as np
import rebound
import nbody
import survey_all as sa

HERE = os.path.dirname(os.path.abspath(__file__))
NC = int(sys.argv[1]) if len(sys.argv) > 1 else 50
BACK = float(sys.argv[2]) if len(sys.argv) > 2 else 500
FWD = float(sys.argv[3]) if len(sys.argv) > 3 else 700
PREC = 1.397  # deg/century, general precession in longitude
VENUS = 28.74
path = os.path.join(HERE, "data", "sbdb_cov_2026ED138.json")
if not os.path.exists(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(nbody.urllib.request.urlopen(
        "https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2026%20ED138&cov=mat&full-prec=1&phys-par=1",
        timeout=60, context=nbody.ctx()).read().decode())
d = json.load(open(path))
cv = d["orbit"]["covariance"]
idx = {l: k for k, l in enumerate(cv["labels"])}
nom = np.array([float(e["value"]) for e in cv["elements"]])
C = np.array([[float(x) for x in r] for r in cv["data"]])
epoch = float(cv["epoch"])
S = np.vstack([nom, np.random.default_rng(1).multivariate_normal(nom, C, NC)])
e, q, tp, om, w, inc = (S[:, idx[k]] for k in ("e", "q", "tp", "node", "peri", "i"))
a = q / (1 - e)
ma = np.degrees(np.sqrt(nbody.K2 / a ** 3) * (epoch - tp)) % 360
hx, hv = sa.kepler_state(a, e, inc, om, w, ma, nbody.K2)
sa.EPOCH = epoch
pl = sa.planets.__wrapped__() if hasattr(sa.planets, "__wrapped__") else None
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_J2000_frame
eph = load_file(os.path.join(HERE, "data", "de440.bsp")); t0 = load.timescale(builtin=True).tdb_jd(epoch)
pl = {}
for n, k in {"Sun": "sun", "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter",
             "Uranus": "uranus barycenter", "Neptune": "neptune barycenter"}.items():
    p = eph[k].at(t0)
    pl[n] = (p.frame_xyz(ecliptic_J2000_frame).au, p.frame_xyz_and_velocity(ecliptic_J2000_frame)[1].au_per_d)
xs, vs = pl["Sun"]
NAMES = ["Jupiter", "Saturn", "Uranus", "Neptune"]


def sample(years, every=4.0):
    sim = rebound.Simulation(); sim.G = nbody.K2
    for n in ["Sun"] + NAMES:
        x, v = pl[n]; sim.add(m=nbody.MASSIVE[n][1], x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = 5
    for x, v in zip(hx, hv):
        sim.add(m=0, x=x[0] + xs[0], y=x[1] + xs[1], z=x[2] + xs[2], vx=v[0] + vs[0], vy=v[1] + vs[1], vz=v[2] + vs[2])
    sim.integrator = "whfast"; sim.dt = 4.0 * np.sign(years)
    buf = np.zeros((sim.N, 3)); T, L = [], []
    for s in range(0, int(abs(years) * 365.25 / every) + 1):
        sim.integrate(s * every * np.sign(years), exact_finish_time=0)
        sim.serialize_particle_data(xyz=buf)
        r = buf - buf[0]
        T.append(epoch + sim.t); L.append(np.degrees(np.arctan2(r[:, 1], r[:, 0])) % 360)
    return np.array(T), np.array(L)


tb, Lb = sample(-BACK); tf, Lf = sample(FWD)
T = np.concatenate([tb[::-1], tf[1:]]); L = np.vstack([Lb[::-1], Lf[1:]])
yr = 2000 + (T - 2451545.0) / 365.25


def conj(i, j):
    """conjunction times (years) and J2000 longitudes of particles i and j"""
    dd = nbody.wrap(L[:, i] - L[:, j])
    k = np.where((np.sign(dd[:-1]) != np.sign(dd[1:])) & (np.abs(dd[:-1] - dd[1:]) < 90))[0]
    f = dd[k] / (dd[k] - dd[k + 1])
    lon = (L[k, j] + f * nbody.wrap(L[k + 1, j] - L[k, j])) % 360
    return yr[k] + f * (yr[k + 1] - yr[k]), lon


def figure(t, lon, n):
    """drift (deg/century, J2000) and worst wobble about a linear trend over the n tracks"""
    dr, wob = [], []
    for j in range(n):
        tt, ll = t[j::n], np.degrees(np.unwrap(np.radians(lon[j::n])))
        if len(tt) < 3:
            return None
        c = np.polyfit(tt, ll, 1); dr.append(c[0] * 100); wob.append(np.max(np.abs(ll - np.polyval(c, tt))))
    return np.mean(dr), max(wob), len(t) // n


rows = []
for pi, pn in enumerate(NAMES, start=1):
    for n in range(1, 31):
        res = []
        for c in range(len(a)):
            t, lon = conj(5 + c, pi)
            f = figure(t, lon, n)
            if f is None:
                break
            res.append(f)
        if len(res) < len(a):
            break
        dr = np.array([r[0] for r in res]); wb = np.array([r[1] for r in res])
        t, lon = conj(5, pi)
        rows.append(dict(pair=f"ED138-{pn}", n=n, period_y=n * np.median(np.diff(t)), returns=res[0][2],
                         drift_j2000=dr[0], drift_trop=dr[0] + PREC, clone_sd=dr.std(), wobble=wb[0],
                         wobble_max=wb.max(), first=t[0], last=t[-1], vertices=sorted(lon[:n] % 360)))
os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
with open(os.path.join(HERE, "out", "ed138_figures.csv"), "w") as fh:
    fh.write("pair,n,period_y,returns,drift_j2000_deg_c,drift_tropical_deg_c,clone_sd_deg_c,wobble_deg,wobble_max_clones_deg\n")
    for r in rows:
        fh.write("{pair},{n},{period_y:.1f},{returns},{drift_j2000:.3f},{drift_trop:.3f},{clone_sd:.3f},{wobble:.2f},{wobble_max:.2f}\n".format(**r))
ok = [r for r in rows if r["returns"] >= 3 and (r["last"] - r["first"]) >= 300 and abs(r["drift_trop"]) < VENUS]
ok.sort(key=lambda r: abs(r["drift_trop"]) + r["wobble"])
print(f"ED138 orbit: a={a[0]:.3f} AU e={e[0]:.4f} i={inc[0]:.2f}; {NC} covariance clones; span {yr[0]:.0f}-{yr[-1]:.0f}")
print(f"{len(ok)} pair figures beat the Venus pentagram (|drift| < {VENUS} deg/c tropical, >=3 returns, >=300 y)")
for r in ok[:10]:
    print(f"{r['pair']:15s} n={r['n']:2d} period {r['period_y']:6.1f} y returns {r['returns']:3d}  drift {r['drift_trop']:+7.2f} deg/c tropical "
          f"({r['drift_j2000']:+.2f} J2000, clone sd {r['clone_sd']:.3f})  wobble {r['wobble']:.2f} (clones max {r['wobble_max']:.2f})")
best = ok[0]
print("best figure vertices (J2000 lon, first n conjunctions):", ", ".join(f"{v:.1f}" for v in best["vertices"]))
