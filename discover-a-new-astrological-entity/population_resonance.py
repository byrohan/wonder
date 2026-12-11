"""Population test: does the 3:2 resonant-angle libration predict how well a
plutino's Neptune conjunction point is held?  For every 1-vertex body in
out/survey_all.csv with 38.8 < a < 40.2 AU, integrate +-YEARS (same model and
SBDB elements as survey_all.py), measure the half-range of
phi = 3*lambda - 2*lambda_N - varpi (barycentric osculating) and the drift of
varpi, and compare 2*halfrange + drift with the measured worst excursion."""
import csv, os, sys
import numpy as np
import survey_all as S

YEARS = float(sys.argv[1]) if len(sys.argv) > 1 else 20000
rows = {r["pdes"]: r for r in csv.DictReader(open(os.path.join(S.HERE, "out", "survey_all.csv")))
        if r["vertices"] == "1" and 38.8 < float(r["a"]) < 40.2}
bl = [b for b in S.bodies() if b["pdes"] in rows]
pl = S.planets(); xs, vs = pl["Sun"]
f = lambda k: np.array([float(b[k]) for b in bl])
hx, hv = S.kepler_state(f("a"), f("e"), f("i"), f("om"), f("w"), f("ma"), S.nbody.K2)


def series(years, every=50.0):
    sim = S.rebound.Simulation(); sim.G = S.nbody.K2
    for n in ["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"]:
        x, v = pl[n]; sim.add(m=S.nbody.MASSIVE[n][1], x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = 5
    for x, v in zip(hx, hv):
        sim.add(m=0, x=x[0] + xs[0], y=x[1] + xs[1], z=x[2] + xs[2], vx=v[0] + vs[0], vy=v[1] + vs[1], vz=v[2] + vs[2])
    sim.integrator = "whfast"; sim.dt = 20.0 * np.sign(years)
    phi, pom = [], []
    for s in range(1, int(abs(years) / every) + 1):
        sim.integrate(s * every * 365.25 * np.sign(years), exact_finish_time=0)
        com = sim.com(last=5); ps = sim.particles
        lN = ps[4].orbit(primary=com).l
        o = [ps[5 + j].orbit(primary=com) for j in range(len(bl))]
        phi.append([np.degrees(3 * q.l - 2 * lN - q.pomega) for q in o])
        pom.append([np.degrees(q.pomega) for q in o])
    return np.array(phi), np.array(pom)


pf, wf = series(YEARS); pb, wb = series(-YEARS)
phi = np.vstack([pb[::-1], pf]); pom = np.vstack([wb[::-1], wf])
out = []
for j, b in enumerate(bl):
    d = S.nbody.wrap(phi[:, j] - 180)
    w = np.degrees(np.unwrap(np.radians(pom[:, j])))
    hr, dr = np.ptp(d) / 2, np.ptp(w)
    out.append((rows[b["pdes"]]["name"], hr, dr, 2 * hr + dr, float(rows[b["pdes"]]["worst_excursion_deg"])))
out.sort(key=lambda r: r[4])
with open(os.path.join(S.HERE, "out", "population_resonance.csv"), "w") as fh:
    fh.write("name,phi_halfrange_deg,varpi_drift_deg,predicted_deg,measured_excursion_deg\n")
    for r in out:
        fh.write("%s,%.2f,%.2f,%.2f,%.2f\n" % r)
p = np.array([r[3] for r in out]); m = np.array([r[4] for r in out])
lib = np.array([r[1] for r in out]) < 90
print(f"{len(out)} plutinos; {lib.sum()} librate (half-range < 90 deg)")
print(f"Spearman-like rank correlation (librating): {np.corrcoef(np.argsort(np.argsort(p[lib])), np.argsort(np.argsort(m[lib])))[0, 1]:.3f}")
print(f"median measured/predicted (librating): {np.median(m[lib] / p[lib]):.2f}")
for r in out[:8]:
    print("%-28s phi half-range %5.1f  varpi drift %4.1f  predicted %5.1f  measured %5.1f" % r)
