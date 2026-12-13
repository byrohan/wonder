#!/usr/bin/env python3
"""Which way of flying the line do the tests themselves favour?

Section 80 found three assumptions that would take the aircraft off the map: a one-way run north, a one-way run
south, and 157/337 flown as a heading with the wind not allowed for.  The simulation gives each of these a
likelihood without being asked: the share of simulated flights that pass every test the record sets (not seen
from Howland or the Itasca on the way, strength 5 inside 87 nm at 1912, 1928 and 2013 GMT, the signal no weaker
than at 1815, no call heard after 2013), times the chance of coming down unnoticed, times the chance the sonar
of 2002 to 2017 would not have found it.  This prints that number for each way of flying, against the
consolidated map's own.

    python3 evidence.py        # out/evidence.json   (about ten minutes)
"""
import json
import os

import numpy as np

import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 8
WAYS = {
    "as the map stands (turning back and forth, either way first)": {},
    "one way north, no turning back": dict(reversals=False, first_north=1.0),
    "one way south, no turning back": dict(reversals=False, first_north=0.0),
    "first leg north (80%)": dict(first_north=0.8),
    "first leg south (80%)": dict(first_north=0.2),
    "short legs (8-20 min)": dict(leg_mean=(0.13, 0.33)),
    "long legs (45-90 min)": dict(leg_mean=(0.75, 1.5)),
    "drift east 4 kt": dict(drift_mean=4.0),
    "drift west-south-west 14 kt (157/337 flown as a heading)": dict(drift_mean=-14.0),
    "line fell 20 nm short of Howland": dict(across_mean=-20.0),
    "line overshot Howland by 20 nm": dict(across_mean=20.0),
    "spread across the line 10 nm": dict(across_sd=10.0),
    "spread across the line 25 nm": dict(across_sd=25.0),
    "navigation: no fix after Nukumanu": dict(scen_weights=(1, 0, 0, 0)),
    "navigation: one star fix": dict(scen_weights=(0, 1, 0, 0)),
    "navigation: wind measured at the fix": dict(scen_weights=(0, 0, 1, 0)),
    "navigation: late fix": dict(scen_weights=(0, 0, 0, 1)),
    "fuel ends soon after 2013": dict(soon_share=1.0),
}


def main():
    arr = where.arrivals()
    E = where.field()
    un = unnoticed()
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    res = {}
    for name, ch in WAYS.items():
        P = dict(where.BASE, **where.CONS["consolidated"])
        P.update(ch)
        rng = np.random.default_rng(1937)
        fit, unn, unf, ins = [], [], [], []
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            g, diag = where.run(P, a, E, seed=9000 + k)
            wts = dict(zip(where.SCENARIOS, P["scen_weights"]))
            tot = sum(wts[s] for s in diag if not s.startswith("_"))
            fit.append(sum(wts[s] * diag[s]["mean_weight"] for s in diag if not s.startswith("_")) / tot)
            ins.append(sum(wts[s] * diag[s]["share_inside_map"] for s in diag if not s.startswith("_")) / tot)
            unn.append(float((g * un).sum()))
            unf.append(float((g * un * (1 - fs)).sum() / (g * un).sum()))
        res[name] = dict(flights_passing_every_test=float(np.mean(fit)), spread_over_runs=float(np.std(fit)), ending_inside_the_grid=round(float(np.mean(ins)), 3),
                         chance_of_coming_down_unnoticed=round(float(np.mean(unn)), 3), chance_the_sonar_missed_it=round(float(np.mean(unf)), 3))
        res[name]["all_together"] = res[name]["flights_passing_every_test"] * res[name]["chance_of_coming_down_unnoticed"] * res[name]["chance_the_sonar_missed_it"]
        print(name, res[name], flush=True)
    ref = res["as the map stands (turning back and forth, either way first)"]
    for v in res.values():
        v["tests_against_the_map_as_it_stands"] = round(v["flights_passing_every_test"] / ref["flights_passing_every_test"], 2)
        v["all_together_against_the_map_as_it_stands"] = round(v["all_together"] / ref["all_together"], 2)
        v["flights_passing_every_test"] = round(v["flights_passing_every_test"], 5)
        v["spread_over_runs"] = round(v["spread_over_runs"], 5)
        v["all_together"] = round(v["all_together"], 5)
    json.dump(dict(runs=RUNS, ways=res), open(os.path.join(O, "evidence.json"), "w"), indent=1)
    for k, v in res.items():
        print("%-62s tests x%.2f   all x%.2f" % (k, v["tests_against_the_map_as_it_stands"], v["all_together_against_the_map_as_it_stands"]))


if __name__ == "__main__":
    main()
