#!/usr/bin/env python3
"""What does the 1030 GMT 'ship in sight ahead' call do to the end of the flight?

Two candidate ships: USS Ontario on her guard station (2 59 S 165 23 E, from her deck log as quoted by
researchers) and the Nauru-bound steamer found in ICOADS (dead-reckoned to 1 40 S 167 17 E at 1030 GMT).
For each, put the aircraft a few to a few tens of miles short of the ship at 1030 GMT, then ask:
  - what ground speed and true airspeed does Lae -> that point need (and 0718 position -> that point)?
  - what true airspeed does that point -> Howland sun line by ~1912 GMT need, under the 20CRv3 headwinds?
  - how much fuel is left at 1912, when do the tanks run dry, can she still reach Gardner?
Same fuel model and priors as flight.py.  Run winds.py and ships.py first.  Writes out/sighting.json, out/sighting.png
"""
import os, json
import numpy as np, pandas as pd
from common import *
from flight import g

HERE = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(HERE, "out")
rng = np.random.default_rng(1030)
N = 300_000
EDGES = np.array([1.0, 4.0, 7.0, 10.0, 1e9]); RATES = np.array([60.0, 51.0, 43.0, 38.0])

def sched(t0, t1):
    """Johnson-schedule fuel (gal, unscaled) between hours t0 and t1 (arrays), cruise part only (t >= 1)."""
    used = np.zeros_like(t1)
    for i in range(4):
        used += RATES[i] * np.clip(np.minimum(t1, EDGES[i + 1]) - np.maximum(t0, EDGES[i]), 0, None)
    return used

def run(ship_name, ship, via_fix):
    df = pd.read_csv(os.path.join(O, "winds_along_route.csv"))
    lae, how = PLACES["Lae"], PLACES["Howland"]
    brg = float(gc_bearing(*P0718_DM, *how))
    t_s = rng.uniform(10.4, 10.6, N)                       # time of the call
    rng_ahead = rng.uniform(5, 35, N)                      # ship that far ahead
    lat_off = rng.normal(0, 8, N)                          # aircraft left/right of the line to the ship
    # aircraft position: back along the reciprocal of its own track from the ship
    app = float(gc_bearing(*P0718_DM, *ship))              # direction of approach to the ship
    pla, plo = gc_dest(ship[0], ship[1], (app + 180) % 360, rng_ahead)
    pla, plo = gc_dest(pla, plo, (app + 90) % 360, lat_off)
    dA = (gc_dist(*lae, *P0718_DM) + gc_dist(P0718_DM[0], P0718_DM[1], pla, plo)) if via_fix else gc_dist(lae[0], lae[1], pla, plo)
    dA = dA + rng.uniform(0, 30, N)                        # weather detours on the first half
    d_fix = gc_dist(P0718_DM[0], P0718_DM[1], pla, plo)
    dB = gc_dist(pla, plo, *how) + rng.normal(0, 12, N)    # to the sun line through Howland
    t_arr = rng.uniform(18.9, 19.2, N)
    # headwinds from 20CRv3 along the route, split at the sighting longitude; one correlated error for the whole flight
    cut = float(np.median(plo))
    hwA = float(df[(df.gmt >= 1) & (df.lon <= cut)].headwind.mean()); hwB = float(df[df.lon > cut].headwind.mean())
    hw_climb = float(df[df.gmt < 1].headwind.mean()); sd = float(df.sd_head.mean())
    eps = rng.normal(0, sd, N)
    d1 = rng.uniform(105, 125, N) - (hw_climb + eps)
    gsA = (dA - d1) / (t_s - 1.0); tasA = gsA + hwA + eps
    gsB = dB / (t_arr - t_s); tasB = gsB + hwB + eps
    gs_fix = d_fix / (t_s - 7.3)
    v0 = rng.normal(130, 3, N); k = rng.uniform(0.30, 0.50, N); m = rng.lognormal(0, 0.05, N)
    used = 100.0 * m + sched(np.ones(N), t_s) * g(tasA / v0, k) * m + sched(t_s, t_arr) * g(tasB / v0, k) * m
    left = np.minimum(rng.normal(1100, 15, N), 1151.0) - used
    flow = 38.0 * m * rng.uniform(0.95, 1.15, N)
    t_dry = np.where(left > 0, t_arr + left / flow, t_arr)
    alive = t_dry > 20.22
    # Gardner from the Howland area, leaving 2015-2030 GMT (same assumptions as flight.py)
    gard = PLACES["Gardner (Nikumaroro)"]; dist = float(gc_dist(*how, *gard))
    t_need = rng.uniform(20.25, 20.5, N) + dist / (rng.uniform(120, 135, N) - 5.0)
    q = lambda x, w=None: [round(float(v), 1) for v in np.percentile(x if w is None else x[w], [5, 50, 95])]
    plaus = (np.abs(tasA - v0) < 10) & (np.abs(tasB - v0) < 10)      # both halves within 10 kt of the planned speed
    return dict(ship=ship_name, route="Lae - 0718 position - ship" if via_fix else "Lae direct to ship",
                aircraft_lon_at_1030_p5_50_95=q(plo), gs_lae_to_sighting_kt=q(gsA), tas_first_part_kt=q(tasA),
                gs_0718fix_to_sighting_kt=q(gs_fix), gs_sighting_to_howland_kt=q(gsB), tas_second_part_kt=q(tasB),
                headwind_first_second_kt=[round(hwA, 1), round(hwB, 1)],
                share_of_draws_with_both_parts_within_10kt_of_plan=round(float(plaus.mean()), 3),
                fuel_left_1912_gal=q(left), p_airborne_2013=round(float(alive.mean()), 3),
                tanks_dry_gmt_h_given_airborne_2013=[round(float(v), 2) for v in np.percentile(t_dry[alive], [5, 25, 50, 75, 95])],
                p_dry_before_2100_given_airborne_2013=round(float((t_dry[alive] < 21.0).mean()), 3),
                p_reach_gardner_given_airborne_2013=round(float((t_dry[alive] >= t_need[alive]).mean()), 3)), (tasA, tasB, t_dry, alive)

def main():
    steamer = json.load(open(os.path.join(O, "ships_summary.json")))["nauru_ship"]["pos_1030_2jul"]
    steamer = (steamer["lat"], steamer["lon"])
    out, keep = [], {}
    for name, ship, via in (("USS Ontario", ONTARIO, True), ("Nauru steamer (ICOADS 379140)", steamer, True), ("Nauru steamer (ICOADS 379140)", steamer, False)):
        r, arr = run(name, ship, via); out.append(r); keep[name + ("" if via else " direct")] = arr
        print(json.dumps(r, indent=1))
    json.dump(out, open(os.path.join(O, "sighting.json"), "w"), indent=1)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for (lab, (tasA, tasB, t_dry, alive)), c in zip(keep.items(), ("navy", "crimson", "orange")):
        ax[0].hist(tasB, bins=100, histtype="step", color=c, label=lab, density=True)
        ax[1].hist(t_dry[alive], bins=100, histtype="step", color=c, label=lab, density=True)
    ax[0].axvline(130, color="k", ls="--"); ax[0].set_xlabel("true airspeed needed from the sighting to the Howland line by ~1912 GMT (kt)"); ax[0].legend(fontsize=7)
    ax[1].axvline(20.22, color="k", ls="--"); ax[1].set_xlabel("tanks dry, GMT hour (given airborne at 2013)"); ax[1].set_xlim(20, 27)
    plt.tight_layout(); plt.savefig(os.path.join(O, "sighting.png"), dpi=110)

if __name__ == "__main__":
    main()
