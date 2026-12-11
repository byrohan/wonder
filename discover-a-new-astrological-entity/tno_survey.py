"""Survey every large TNO (JPL SBDB, H < 5) for Neptune conjunction points or
figures that resonance holds in place.

1. SBDB query: TNOs with H < 5 plus orbit quality (condition code, data arc).
2. One Horizons request per body for its barycentric J2000-ecliptic state at
   JD 2451545.0 (0.5 s pause between requests; cached in data/tno_states.json).
3. All bodies are test particles in the nbody.py model (Sun+J,S,U,N),
   +-20,000 y, 20-day step.
4. Neptune conjunctions -> for n = 1..14 interleaved tracks, the worst track
   excursion as a fraction of the spacing 360/n (tno_figures.py method).
Output: out/tno_survey.csv, sorted by that fraction; < 50% counts as held.
"""
import csv, json, os, ssl, time, urllib.parse, urllib.request
import numpy as np
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))


def get(url):
    return urllib.request.urlopen(url, timeout=120, context=nbody.ctx()).read().decode()


def tno_list():
    path = os.path.join(HERE, "data", "tno_list2.json")
    if not os.path.exists(path):
        q = {"fields": "spkid,full_name,pdes,a,e,i,H,condition_code,data_arc", "sb-class": "TNO",
             "sb-cdata": json.dumps({"AND": ["H|LT|5.0"]})}
        open(path, "w").write(get("https://ssd-api.jpl.nasa.gov/sbdb_query.api?" + urllib.parse.urlencode(q)))
    d = json.load(open(path))
    return [dict(zip(d["fields"], r)) for r in d["data"]]


def states(bodies):
    path = os.path.join(HERE, "data", "tno_states.json")
    st = json.load(open(path)) if os.path.exists(path) else {}
    for b in bodies:
        if b["pdes"] in st:
            continue
        q = dict(format="text", COMMAND=(f"'{b['pdes']};'" if b["pdes"].isdigit() else f"'DES={b['pdes']};'"), OBJ_DATA="'NO'", MAKE_EPHEM="'YES'",
                 EPHEM_TYPE="'VECTORS'", CENTER="'500@0'", TLIST="'2451545.0'", VEC_TABLE="'2'",
                 CSV_FORMAT="'YES'", OUT_UNITS="'AU-D'")
        txt = get("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q))
        if "$$SOE" in txt:
            p = [x.strip() for x in txt.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
            st[b["pdes"]] = [float(x) for x in p[2:8]]
        else:
            print("no state for", b["full_name"], txt[:200].replace("\n", " "))
        json.dump(st, open(path, "w"))
        time.sleep(0.5)
    return st


def main():
    bodies = tno_list()
    st = states(bodies)
    base = nbody.init_states()
    s2 = {k: base[k] for k in nbody.MASSIVE}
    meta = {}
    for b in bodies:
        if b["pdes"] in st:
            s2[b["pdes"]] = st[b["pdes"]]
            meta[b["pdes"]] = b
    nbody.TEST = {k: None for k in meta}
    t1, l1, names = nbody.integrate(s2, 20000, 20.0, 2)
    t2, l2, _ = nbody.integrate(s2, -20000, 20.0, 2)
    t = np.concatenate([t2[::-1], t1]); lon = np.concatenate([l2[::-1], l1])
    iN = names.index("Neptune")
    out = []
    for j, n in enumerate(names):
        if n not in meta:
            continue
        d = nbody.wrap(lon[:, iN] - lon[:, j])
        i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
        if len(i) < 6:
            continue
        f = d[i] / (d[i] - d[i + 1])
        L = (lon[i, j] + f * nbody.wrap(lon[i + 1, j] - lon[i, j])) % 360
        tc = t[i] + f * (t[i + 1] - t[i])
        best = None
        for nv in range(1, 15):
            if len(L) < 3 * nv:
                break
            exc = max(np.ptp(np.degrees(np.unwrap(np.radians(L[k::nv])))) for k in range(nv))
            fr = exc / (360 / nv)
            if best is None or fr < best[2]:
                best = (nv, exc, fr)
        nv, exc, fr = best
        m = meta[n]
        # most recent conjunction before 2030
        past = np.where(tc < 2451545.0 + 30 * 365.25)[0]
        last = (2000 + (tc[past[-1]] - 2451545) / 365.25, L[past[-1]]) if len(past) else (np.nan, np.nan)
        out.append(dict(name=m["full_name"].strip(), a=m["a"], e=m["e"], H=m["H"], cond=m["condition_code"],
                        arc_days=m["data_arc"], conj=len(L), vertices=nv, worst_excursion_deg=round(exc, 1),
                        frac_of_spacing=round(fr, 3), held=fr < 0.5, period_y=round(nv * np.mean(np.diff(tc)) / 365.25),
                        last_conj_year=round(last[0], 1), last_conj_lon_J2000=round(last[1], 2)))
    out.sort(key=lambda r: r["frac_of_spacing"])
    with open(os.path.join(HERE, "out", "tno_survey.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(f"{len(out)} bodies; held: {sum(r['held'] for r in out)}")
    for r in out[:25]:
        print(f"{r['name'][:28]:28s} a={r['a']:>6s} e={r['e']:>6s} cc={r['cond']!s:>2s} n={r['vertices']:2d} "
              f"exc={r['worst_excursion_deg']:6.1f} ({100 * r['frac_of_spacing']:5.1f}%) P={r['period_y']:5d}y last {r['last_conj_year']} @ {r['last_conj_lon_J2000']}")


if __name__ == "__main__":
    main()
