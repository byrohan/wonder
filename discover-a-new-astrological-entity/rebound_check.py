"""Re-derive the held Neptune conjunction points with REBOUND (WHFast symplectic
integrator, Rein & Tamayo 2015), an N-body code independent of nbody.py.
Same physical model and initial states (data/nbody_init.json, data/tno_states.json),
20-day step, +-20,000 y by default (argv[1] = years each way), heliocentric longitudes sampled every 40 days."""
import json, os, sys
import numpy as np
import rebound
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
TP = {"Pluto": "Pluto", "38628": "Huya", "82075": "2000 YW134", "225088": "Gonggong", "90482": "Orcus", "28978": "Ixion"}
NV = {"2000 YW134": 5, "Gonggong": 7}
st = nbody.init_states(); st.update(nbody.tno_states([k for k in (sys.argv[2:] or TP) if k != "Pluto"]))


def run(years):
    sim = rebound.Simulation()
    sim.G = nbody.K2
    for n, (_, m) in nbody.MASSIVE.items():
        x = st[n]; sim.add(m=m, x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
    sim.N_active = len(nbody.MASSIVE)
    for k in TP:
        x = st[k]; sim.add(m=0, x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
    sim.integrator = "whfast"
    sim.dt = 20.0 if years > 0 else -20.0
    times = 2451545.0 + np.arange(1, int(abs(years) * 365.25 / 40)) * 40.0 * np.sign(years)
    lon = np.empty((len(times), sim.N))
    for i, t in enumerate(times):
        sim.integrate(t - 2451545.0, exact_finish_time=0)
        ps = sim.particles
        sx, sy = ps[0].x, ps[0].y
        lon[i] = [np.degrees(np.arctan2(p.y - sy, p.x - sx)) % 360 for p in ps]
    return times, lon


YEARS = float(sys.argv[1]) if len(sys.argv) > 1 else 20000
if len(sys.argv) > 2:  # optional list of body keys (SBDB numbers) instead of the default set
    TP = {k: k for k in sys.argv[2:]}
tf, lf = run(YEARS); tb, lb = run(-YEARS)
t = np.concatenate([tb[::-1], tf]); lon = np.concatenate([lb[::-1], lf])
iN = 4
save = []
for j, (k, name) in enumerate(TP.items(), start=5):
    d = nbody.wrap(lon[:, iN] - lon[:, j])
    i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
    f = d[i] / (d[i] - d[i + 1])
    L = (lon[i, j] + f * nbody.wrap(lon[i + 1, j] - lon[i, j])) % 360
    tc = t[i] + f * (t[i + 1] - t[i])
    save += [(name, f"{2000 + (a - 2451545) / 365.25:.1f}", f"{b:.3f}") for a, b in zip(tc, L)]
    nv = NV.get(name, 1)
    exc = max(np.ptp(np.degrees(np.unwrap(np.radians(L[q::nv])))) for q in range(nv))
    print(f"{name:11s} conj {len(L):3d}  vertices {nv}  worst excursion over {2 * YEARS / 1000:.0f} ky {exc:6.1f} deg")

import csv
with open(os.path.join(HERE, "out", f"rebound_conj_{int(YEARS)}.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["body", "year", "lon_J2000_deg"]); w.writerows(save)
