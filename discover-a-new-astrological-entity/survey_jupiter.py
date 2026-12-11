"""Same test as survey_all.py, but for Jupiter and the asteroids in its 3:2
resonance region (Hildas): numbered asteroids with 3.70 < a < 4.20 AU,
e < 0.35, i < 20 deg, H < 13, condition code <= 1 (one SBDB query,
data/hilda_elements.json). Here the conjunction cycle is ~24 years, a human
time scale. REBOUND WHFast, 5-day step, +-YEARS (default 3000), Jupiter
conjunctions detected every 10 days. Output: out/survey_jupiter.csv."""
import csv, json, os, sys
import numpy as np
import rebound
import nbody
import survey_all as sa

HERE = os.path.dirname(os.path.abspath(__file__))
YEARS = float(sys.argv[1]) if len(sys.argv) > 1 else 3000
d = sa.sbdb_elements("hilda_elements.json", ["a|RG|3.70|4.20", "e|LT|0.35", "i|LT|20", "H|LT|13", "condition_code|LE|1"],
                     {"sb-kind": "a", "sb-ns": "n"})
bl = [dict(zip(d["fields"], r)) for r in d["data"] if float(dict(zip(d["fields"], r))["epoch"]) == sa.EPOCH]
pl = sa.planets()
xs, vs = pl["Sun"]
arr = lambda k: np.array([float(b[k]) for b in bl])
hx, hv = sa.kepler_state(arr("a"), arr("e"), arr("i"), arr("om"), arr("w"), arr("ma"), nbody.K2)


def build():
    sim = rebound.Simulation(); sim.G = nbody.K2
    for n in ["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"]:
        x, v = pl[n]; sim.add(m=nbody.MASSIVE[n][1], x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = 5
    for x, v in zip(hx, hv):
        sim.add(m=0, x=x[0] + xs[0], y=x[1] + xs[1], z=x[2] + xs[2], vx=v[0] + vs[0], vy=v[1] + vs[1], vz=v[2] + vs[2])
    sim.integrator = "whfast"
    return sim


cf = sa.run(build, YEARS, len(bl), ti=1, dt=5.0, every=10.0)
cb = sa.run(build, -YEARS, len(bl), ti=1, dt=5.0, every=10.0)
out = []
for j, b in enumerate(bl):
    ev = sorted(cb[j] + cf[j])
    if len(ev) < 20:
        continue
    t = np.array([e[0] for e in ev]); L = np.array([e[1] for e in ev])
    best = None
    for nv in range(1, 8):
        if len(L) // nv < 20:
            break
        exc = max(np.ptp(np.degrees(np.unwrap(np.radians(L[k::nv])))) for k in range(nv))
        fr = exc / (360 / nv)
        if best is None or fr < best[2]:
            best = (nv, exc, fr)
    nv, exc, fr = best
    past = np.where(t < 2461385)[0]  # before 2027
    lc = (2000 + (t[past[-1]] - 2451545) / 365.25, L[past[-1]]) if len(past) else (np.nan, np.nan)
    out.append(dict(name=b["full_name"].strip(), a=b["a"], e=b["e"], H=b["H"], conj=len(L), vertices=nv,
                    worst_excursion_deg=round(exc, 1), frac=round(fr, 3), held=fr < 0.5,
                    synodic_y=round(np.mean(np.diff(t)) / 365.25, 2), last_conj=round(lc[0], 2), last_lon_J2000=round(lc[1], 2)))
out.sort(key=lambda r: r["frac"])
with open(os.path.join(HERE, "out", "survey_jupiter.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print(f"{len(bl)} asteroids, {len(out)} measured, held: {sum(r['held'] for r in out)}")
for r in out[:15]:
    print(f"{r['name'][:28]:28s} a={r['a']} e={r['e']} n={r['vertices']} exc={r['worst_excursion_deg']:6.1f} ({100 * r['frac']:4.1f}%) "
          f"syn={r['synodic_y']}y last {r['last_conj']} @ {r['last_lon_J2000']}")
