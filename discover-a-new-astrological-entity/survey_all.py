"""Survey all ~1600 well-observed TNOs (SBDB condition code <= 3) for
resonance-held Neptune conjunction points / figures.

* One SBDB query gives osculating heliocentric ecliptic-J2000 elements at the
  common epoch JD 2461200.5 TDB (data/tno_elements.json).
* Sun and giant planets at that epoch: barycentric, ecliptic J2000, from DE440
  (skyfield), same masses as nbody.py (inner planets merged into the Sun).
* REBOUND WHFast, 20-day step, +-YEARS (default 20,000). Conjunctions with
  Neptune are detected on the fly every 40 days (sign change of the
  heliocentric longitude difference, linear interpolation).
* Bodies must complete >= 5 orbits in the span (a < (2*YEARS/5)^(2/3) AU).
* For each body, n = 1..14 interleaved vertex tracks with >= 20 returns per
  track; score = worst track excursion / (360/n). < 0.5 = held.
Output: out/survey_all.csv (sorted).
"""
import csv, json, os, sys
import numpy as np
import rebound
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_J2000_frame
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = 2461200.5
YEARS = float(sys.argv[1]) if len(sys.argv) > 1 else 20000
AU_KM = 149597870.7


def kepler_state(a, e, i, om, w, ma, mu):
    i, om, w, M = np.radians([i, om, w, ma])
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    r = a * (1 - e * np.cos(E))
    p = a * (1 - e * e)
    xo, yo = r * np.cos(nu), r * np.sin(nu)
    vxo, vyo = -np.sqrt(mu / p) * np.sin(nu), np.sqrt(mu / p) * (e + np.cos(nu))
    cO, sO, ci, si, cw, sw = np.cos(om), np.sin(om), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci], [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci],
                  [sw * si, cw * si]])
    return np.einsum("ijk,jk->ki", R, np.array([xo, yo])), np.einsum("ijk,jk->ki", R, np.array([vxo, vyo]))


def sbdb_elements(fname, cdata, extra=None):
    """One SBDB query for osculating elements, cached in data/<fname>."""
    import urllib.parse
    path = os.path.join(HERE, "data", fname)
    if not os.path.exists(path):
        q = {"fields": "spkid,full_name,pdes,epoch,e,a,q,i,om,w,ma,H,condition_code,data_arc",
             "sb-cdata": json.dumps({"AND": cdata})}
        q.update(extra or {})
        os.makedirs(os.path.dirname(path), exist_ok=True)
        txt = nbody.urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/sbdb_query.api?" + urllib.parse.urlencode(q),
                                           timeout=180, context=nbody.ctx()).read().decode()
        open(path, "w").write(txt)
    return json.load(open(path))


def bodies():
    d = sbdb_elements("tno_elements.json", ["condition_code|LE|3"], {"sb-class": "TNO"})
    rows = [dict(zip(d["fields"], r)) for r in d["data"]]
    # the body must complete >= 5 orbits in 2*YEARS, otherwise it is trivially "held"
    amax = (2 * YEARS / 5) ** (2 / 3)
    return [r for r in rows if float(r["epoch"]) == EPOCH and float(r["e"]) < 1 and float(r["a"]) < amax]


def planets():
    eph = load_file(os.path.join(HERE, "data", "de440.bsp"))
    t = load.timescale(builtin=True).tdb_jd(EPOCH)
    keys = {"Sun": "sun", "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter",
            "Uranus": "uranus barycenter", "Neptune": "neptune barycenter"}
    out = {}
    for n, k in keys.items():
        pos = eph[k].at(t)
        x = pos.frame_xyz(ecliptic_J2000_frame).au
        v = pos.frame_xyz_and_velocity(ecliptic_J2000_frame)[1].au_per_d
        out[n] = (x, v)
    return out


def run(sim0_builder, years, nb, ti=4, dt=20.0, every=40.0):
    sim = sim0_builder()
    sim.dt = dt if years > 0 else -dt
    N = sim.N
    buf = np.zeros((N, 3))
    prevd, prevL, conj = None, None, [[] for _ in range(nb)]
    steps = int(abs(years) * 365.25 / every)
    for s in range(1, steps + 1):
        sim.integrate(s * every * np.sign(years), exact_finish_time=0)
        sim.serialize_particle_data(xyz=buf)
        rel = buf - buf[0]
        L = np.degrees(np.arctan2(rel[:, 1], rel[:, 0])) % 360
        d = nbody.wrap(L[ti] - L[5:])
        Lb = L[5:]
        if prevd is not None:
            hit = np.where((np.sign(prevd) != np.sign(d)) & (np.abs(prevd - d) < 90))[0]
            for j in hit:
                f = prevd[j] / (prevd[j] - d[j])
                conj[j].append((EPOCH + (s - 1 + f) * every * np.sign(years),
                                (prevL[j] + f * nbody.wrap(Lb[j] - prevL[j])) % 360))
        prevd, prevL = d, Lb
    return conj


def main():
    bl = bodies()
    pl = planets()
    mu = nbody.K2  # heliocentric osculating elements use GM_sun
    xs, vs = pl["Sun"]
    hx, hv = kepler_state(np.array([float(b["a"]) for b in bl]), np.array([float(b["e"]) for b in bl]),
                          np.array([float(b["i"]) for b in bl]), np.array([float(b["om"]) for b in bl]),
                          np.array([float(b["w"]) for b in bl]), np.array([float(b["ma"]) for b in bl]), mu)

    def build():
        sim = rebound.Simulation()
        sim.G = nbody.K2
        for n in ["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"]:
            x, v = pl[n]
            sim.add(m=nbody.MASSIVE[n][1], x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
        sim.N_active = 5
        for x, v in zip(hx, hv):
            sim.add(m=0, x=x[0] + xs[0], y=x[1] + xs[1], z=x[2] + xs[2], vx=v[0] + vs[0], vy=v[1] + vs[1], vz=v[2] + vs[2])
        sim.integrator = "whfast"
        return sim

    cf = run(build, YEARS, len(bl))
    cb = run(build, -YEARS, len(bl))
    out = []
    for j, b in enumerate(bl):
        ev = sorted(cb[j] + cf[j])
        if len(ev) < 20:
            continue
        t = np.array([e[0] for e in ev]); L = np.array([e[1] for e in ev])
        best = None
        for nv in range(1, 15):
            if len(L) // nv < 20:
                break
            exc = max(np.ptp(np.degrees(np.unwrap(np.radians(L[k::nv])))) for k in range(nv))
            fr = exc / (360 / nv)
            if best is None or fr < best[2]:
                best = (nv, exc, fr)
        if best is None:
            continue
        nv, exc, fr = best
        out.append(dict(name=b["full_name"].strip(), pdes=b["pdes"], a=b["a"], e=b["e"], i=b["i"], H=b["H"],
                        cond=b["condition_code"], conj=len(L), vertices=nv, worst_excursion_deg=round(exc, 1),
                        frac=round(fr, 3), held=fr < 0.5, period_y=round(nv * np.mean(np.diff(t)) / 365.25)))
    out.sort(key=lambda r: (r["frac"]))
    with open(os.path.join(HERE, "out", "survey_all.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(f"{len(bl)} bodies integrated, {len(out)} with enough conjunctions, held: {sum(r['held'] for r in out)}")
    for r in out[:30]:
        print(f"{r['name'][:30]:30s} a={r['a']:>6s} e={r['e']:>6s} H={r['H']!s:>5s} cc={r['cond']} n={r['vertices']:2d} "
              f"exc={r['worst_excursion_deg']:6.1f} ({100 * r['frac']:5.1f}%) P={r['period_y']}y")
    for r in out:
        if "Huya" in r["name"] or "YW134" in r["name"]:
            print("check:", r["name"], r["vertices"], r["worst_excursion_deg"])


if __name__ == "__main__":
    main()
