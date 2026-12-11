"""Monte Carlo over the real orbit uncertainty: clones drawn from the JPL SBDB
6x6 covariance (e, q, tp, node, peri, i) of a body, integrated with REBOUND
(model of survey_all.py) for +-YEARS, reporting the spread of the Neptune
conjunction-point excursion.
Usage: cov_clones.py NUMBER [NCLONES=100] [YEARS=20000]"""
import json, os, sys
import numpy as np
import rebound
import nbody
import survey_all as sa
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_J2000_frame

HERE = os.path.dirname(os.path.abspath(__file__))
num = sys.argv[1]; NC = int(sys.argv[2]) if len(sys.argv) > 2 else 100
YEARS = float(sys.argv[3]) if len(sys.argv) > 3 else 20000
path = os.path.join(HERE, "data", f"sbdb_cov_{num}.json")
if not os.path.exists(path):
    open(path, "w").write(nbody.urllib.request.urlopen(
        f"https://ssd-api.jpl.nasa.gov/sbdb.api?sstr={num}&cov=mat&full-prec=1", timeout=60, context=nbody.ctx()).read().decode())
d = json.load(open(path))
cv = d["orbit"]["covariance"]
labels = cv["labels"]
nom = np.array([float(e["value"]) for e in cv["elements"]])
C = np.array([[float(x) for x in row] for row in cv["data"]])
epoch = float(cv["epoch"])
rng = np.random.default_rng(1)
S = np.vstack([nom, rng.multivariate_normal(nom, C, NC)])  # row 0 = nominal
idx = {l: k for k, l in enumerate(labels)}
e, q, tp, om, w, inc = (S[:, idx[k]] for k in ("e", "q", "tp", "node", "peri", "i"))
a = q / (1 - e)
ma = np.degrees(np.sqrt(nbody.K2 / a**3) * (epoch - tp)) % 360
hx, hv = sa.kepler_state(a, e, inc, om, w, ma, nbody.K2)
eph = load_file(os.path.join(HERE, "data", "de440.bsp")); t = load.timescale(builtin=True).tdb_jd(epoch)
pl = {}
for n, k in {"Sun": "sun", "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter",
             "Uranus": "uranus barycenter", "Neptune": "neptune barycenter"}.items():
    pos = eph[k].at(t)
    pl[n] = (pos.frame_xyz(ecliptic_J2000_frame).au, pos.frame_xyz_and_velocity(ecliptic_J2000_frame)[1].au_per_d)
xs, vs = pl["Sun"]


def build():
    sim = rebound.Simulation(); sim.G = nbody.K2
    for n in ["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"]:
        x, v = pl[n]; sim.add(m=nbody.MASSIVE[n][1], x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = 5
    for x, v in zip(hx, hv):
        sim.add(m=0, x=x[0] + xs[0], y=x[1] + xs[1], z=x[2] + xs[2], vx=v[0] + vs[0], vy=v[1] + vs[1], vz=v[2] + vs[2])
    sim.integrator = "whfast"
    return sim


sa.EPOCH = epoch
cf = sa.run(build, YEARS, len(a)); cb = sa.run(build, -YEARS, len(a))
exc = []
for j in range(len(a)):
    L = np.array([x[1] for x in sorted(cb[j] + cf[j])])
    exc.append(np.ptp(np.degrees(np.unwrap(np.radians(L)))))
exc = np.array(exc)
print(f"{d['object']['fullname']}: covariance epoch {epoch}, {NC} clones, +-{YEARS:.0f} y")
print(f"nominal excursion {exc[0]:.1f} deg; clones median {np.median(exc[1:]):.1f}, 5-95% {np.percentile(exc[1:], 5):.1f}-{np.percentile(exc[1:], 95):.1f}, max {exc[1:].max():.1f} deg")
