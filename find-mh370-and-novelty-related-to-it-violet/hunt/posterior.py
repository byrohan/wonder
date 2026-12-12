"""Where do the fitted routes cross the 7th arc once speed limits, reachability and fuel are applied?

Input: results/paths.json (paths.py).  Output: results/posterior.json and figs/posterior.png.

Weights per route: exp(-chi2/2) from the ping timing/frequency fit, times
  * hard limits: Mach <= 0.87, calibrated airspeed between 200 and 330 kt (777 limits),
  * reachability: the 2nd-arc start point must be reachable from the 18:28 UTC position at <= 520 kt,
  * fuel (soft): fuel left at 00:17:30 within +-2,000 kg of zero (fuel.py).
Priors: the five lateral modes, five flight levels and two speed schedules are equally likely; start
latitude on the 2nd arc is uniform.  Each constraint can be switched off to show what it does.
"""
import json
import math
from pathlib import Path

import numpy as np

import fuel
import paths
import sat

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SIG_FUEL = 2000.0
P1828 = (6.95, 95.57)        # on airway N571, 51 NM beyond the last radar fix, where the 18:28 ping ring is crossed
V_MAX = 520.0
BIN = 0.5


def gc_nm(lat1, lon1, lat2, lon2):
    a, b = math.radians(lat1), math.radians(lat2)
    d = math.radians(lon2 - lon1)
    x = math.sin(a) * math.sin(b) + math.cos(a) * math.cos(b) * math.cos(d)
    return math.degrees(math.acos(max(-1.0, min(1.0, x)))) * 60.0


def load():
    rows = json.loads((RES / "paths.json").read_text())["routes"]
    seen, out = set(), []
    for r in rows:
        k = (r["mode"], r["fl"], r["dmach"], r["lat2"], round(r["psi0"], 1), round(r["mach0"], 3))
        if k not in seen:
            seen.add(k)
            out.append(r)
    return out


def annotate(routes):
    atm = paths.Atmos()
    cubes = {fl: atm.cube(fl) for fl in paths.FLS}
    names = ["arc2", "arc3", "arc4", "arc5", "arc6", "arc7"]
    t_arcs = [paths.T[n] for n in names]
    for r in routes:
        cb = cubes[r["fl"]]
        temps = [float(paths.sample(cb, t, np.array([p[0]]), np.array([p[1]]))[2][0]) for t, p in zip(t_arcs, r["pts"])]
        r["fuel_margin"] = fuel.margin(r, temps, t_arcs)
        m_end = r["mach0"] + r["dmach"] * (t_arcs[-1] - t_arcs[0]) / 3600.0
        r["cas_end"] = paths.cas_kt(m_end, r["fl"])
        r["ok_speed"] = bool(r["mach0"] <= 0.87 and r["cas0_kt"] <= 330.0 and r["cas_end"] >= 200.0)
        r["v_req"] = gc_nm(*P1828, r["lat2"], r["lon2"]) / ((paths.T["arc2"] - sat.hms("18:28:15")) / 3600.0)
        r["ok_reach"] = bool(r["v_req"] <= V_MAX)
    return routes


def distribution(routes, use_speed=True, use_reach=True, use_fuel=True):
    edges = np.arange(-45.0, -10.0 + 1e-9, BIN)
    w = np.zeros(len(edges) - 1)
    for r in routes:
        if use_speed and not r["ok_speed"]:
            continue
        if use_reach and not r["ok_reach"]:
            continue
        x = math.exp(-0.5 * r["chi2"])
        if use_fuel:
            x *= math.exp(-0.5 * (r["fuel_margin"] / SIG_FUEL) ** 2)
        i = int(math.floor((r["end_lat"] - edges[0]) / BIN))
        if 0 <= i < len(w):
            w[i] += x
    return edges, (w / w.sum() if w.sum() > 0 else w)


def summary(edges, w):
    c = np.cumsum(w)
    mid = 0.5 * (edges[:-1] + edges[1:])
    q = lambda p: float(np.interp(p, c, edges[1:]))
    return {"median": q(0.5), "p05": q(0.05), "p95": q(0.95), "p16": q(0.16), "p84": q(0.84), "mode": float(mid[int(np.argmax(w))])}


def main():
    routes = annotate(load())
    print("check: BTO at the assumed 18:28:15 position", round(sat.bto(sat.hms("18:28:14.904"), *P1828, 10.4)), "us (observed 12480)")
    cases = {"pings only": (False, False, False), "+ speed limits": (True, False, False),
             "+ reachability": (True, True, False), "+ fuel (all)": (True, True, True),
             "all but fuel sigma x2": None}
    out = {"bin_deg": BIN, "cases": {}}
    for name, flags in cases.items():
        if flags is None:
            global SIG_FUEL
            SIG_FUEL *= 2
            edges, w = distribution(routes)
            SIG_FUEL /= 2
        else:
            edges, w = distribution(routes, *flags)
        s = summary(edges, w)
        out["cases"][name] = {"summary": s, "edges": [float(x) for x in edges], "weights": [float(x) for x in w]}
        print(f"{name:<24} median {s['median']:.1f}  68% {s['p16']:.1f}..{s['p84']:.1f}  90% {s['p05']:.1f}..{s['p95']:.1f}  peak {s['mode']:.2f}")
    ok = [r for r in routes if r["ok_speed"] and r["ok_reach"]]
    for r in ok:
        r["w"] = math.exp(-0.5 * r["chi2"]) * math.exp(-0.5 * (r["fuel_margin"] / SIG_FUEL) ** 2)
    tot = sum(r["w"] for r in ok)
    by_mode = {m: sum(r["w"] for r in ok if r["mode"] == m) / tot for m in paths.MODES}
    by_fl = {fl: sum(r["w"] for r in ok if r["fl"] == fl) / tot for fl in paths.FLS}
    print("share by mode:", {k: round(v, 3) for k, v in by_mode.items()})
    print("share by flight level:", {k: round(v, 3) for k, v in by_fl.items()})
    top = sorted(ok, key=lambda r: -r["w"])[:400]
    out["by_mode"], out["by_fl"] = by_mode, by_fl
    out["top_routes"] = [{k: r[k] for k in ("mode", "fl", "dmach", "lat2", "lon2", "psi0", "mach0", "chi2", "chi2_bto", "chi2_bfo",
                                               "end_lat", "end_lon", "end_trk", "end_gs", "fuel_margin", "v_req", "bfo_1840", "w", "pts")}
                         for r in top]
    for r in out["top_routes"]:
        r["w"] /= tot
    (RES / "posterior.json").write_text(json.dumps(out))
    print("best 8 routes with all constraints:")
    for r in top[:8]:
        print(f"  {r['mode']:<4} FL{r['fl']} M{r['mach0']:.3f}{'↓' if r['dmach'] else ' '} start {r['lat2']:+.2f} trk {r['psi0']:.1f} chi2 {r['chi2']:.1f} "
              f"fuel {r['fuel_margin']:+.0f} kg v_req {r['v_req']:.0f} kt -> {r['end_lat']:.2f} {r['end_lon']:.2f}  w {r['w']/tot:.3f}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for name, style in (("pings only", "C7--"), ("+ reachability", "C0-"), ("+ fuel (all)", "C3-")):
        c = out["cases"][name]
        ax.step(c["edges"][:-1], c["weights"], style, where="post", label=name)
    ax.set_xlim(-43, -20); ax.set_xlabel("latitude where the route crosses the 7th arc"); ax.set_ylabel("share per 0.5 degree")
    ax.legend(); ax.grid(alpha=0.3); ax.set_title("MH370 route fits: where the 7th arc is crossed (this work)")
    fig.savefig(HERE / "figs" / "posterior.png", dpi=120, bbox_inches="tight")


if __name__ == "__main__":
    main()
