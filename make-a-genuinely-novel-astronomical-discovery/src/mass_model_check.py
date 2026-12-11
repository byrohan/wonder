"""Second opinion on the mass: DUSTY00 (Chabrier et al. 2000) and COND03 (Baraffe et al. 2003) isochrones.

characterise_alcor_c.py used BHAC15.  Here the same observables (M_J, M_H, Gaia's Teff) are read through two older,
independent model grids from the Lyon group with different atmospheres (dusty / dust-free), interpolating
between the tabulated isochrones in log age.  Output: out/alcor_c_mass_model_check.json
"""
import os, re, json
import numpy as np

D = lambda *p: os.path.join(os.path.dirname(__file__), "..", *p)
OBS = dict(Mj=11.99, Mh=11.25, Mk=10.84, Teff=2011.0)       # Mk from Ks = 12.79 (twomass_mirror_photometry.py)
ERR = dict(Mj=0.15, Mh=0.15, Mk=0.10, Teff=87.0)
AGES = (0.3, 0.414, 0.5, 0.625, 1.0)
HBMM = 0.072


def read(path):
    iso, age, cols = {}, None, None
    for l in open(path, errors="ignore"):
        m = re.match(r"\s*t \(Gyr\)\s*=\s*([\d.]+)", l)
        if m: age = float(m.group(1)); iso[age] = []; cols = None; continue
        if age is None: continue
        if l.strip().startswith("M/Ms"): cols = [c.lower().replace("'", "") for c in l.split()]; continue
        p = l.split()
        if cols and len(p) == len(cols):
            try: iso[age].append([float(x) for x in p])
            except ValueError: pass
    out = {}
    for a, rows in iso.items():
        if rows: out[a] = {c: np.array(rows)[:, i] for i, c in enumerate(cols)}
    return out


def quantity_at(iso, age, mass, key):
    """Interpolate a model quantity in log age at fixed mass between the bracketing isochrones."""
    ages = sorted(a for a in iso if mass >= iso[a]["m/ms"].min() and mass <= iso[a]["m/ms"].max())
    lo = max([a for a in ages if a <= age], default=None); hi = min([a for a in ages if a >= age], default=None)
    if lo is None or hi is None: return np.nan
    v = [np.interp(mass, iso[a]["m/ms"], iso[a][key]) for a in (lo, hi)]
    return v[0] if lo == hi else v[0] + (v[1] - v[0]) * (np.log10(age) - np.log10(lo)) / (np.log10(hi) - np.log10(lo))


def mass_for(iso, age, key, value):
    grid = np.arange(0.02, 0.1001, 0.0005)
    q = np.array([quantity_at(iso, age, m, key) for m in grid]); ok = np.isfinite(q)
    if ok.sum() < 3: return np.nan
    order = np.argsort(q[ok])
    if value < q[ok].min() or value > q[ok].max(): return np.nan
    return float(np.interp(value, q[ok][order], grid[ok][order]))


if __name__ == "__main__":
    res = dict(observables=OBS, errors=ERR, hydrogen_burning_limit_msun=HBMM)
    for name, f in (("DUSTY00", "DUSTY00_models.txt"), ("COND03", "COND03_models.txt")):
        iso = read(D("data", "ref", "dusty00", f)); key = dict(Mj="mj", Mh="mh", Mk="mk", Teff="teff")
        res[name] = {}
        for age in AGES:
            row = {}
            for k in OBS:
                m = mass_for(iso, age, key[k], OBS[k])
                lo, hi = sorted([mass_for(iso, age, key[k], OBS[k] - ERR[k]), mass_for(iso, age, key[k], OBS[k] + ERR[k])])
                row[k] = dict(mass_msun=m, range=[lo, hi])
            row["at_hydrogen_burning_limit"] = {k: float(quantity_at(iso, age, HBMM, key[k])) for k in OBS}
            res[name][f"{age} Gyr"] = row
            print(name, age, "Gyr | mass from", {k: (round(v["mass_msun"], 4), [round(x, 4) for x in v["range"]]) for k, v in row.items() if k in OBS},
                  "| a 0.072 Msun object would have", {k: round(v, 2) for k, v in row["at_hydrogen_burning_limit"].items()})
    json.dump(res, open(D("out", "alcor_c_mass_model_check.json"), "w"), indent=1)
