#!/usr/bin/env python3
"""Re-run of R46 (Sky) with my own model code: aim 90 nm south of Nauru, test at 1030 GMT exactly, ship
within 12 nm and within 45 deg of the aircraft's heading; four believed-wind combinations
(first leg ESE 13.5 or 25 kt, second leg ENE 18 or E by N 20 kt). Counts out of 380,000 draws."""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU
from common import *

base = L.fc_wind; out = []
for k1 in (13.5, 25.0):
    for d2, k2 in ((67.5, 18.0), (78.75, 20.0)):
        L.fc_wind = belief(d2, k2, kt1=k1); L.rng = np.random.default_rng(157337)
        R = sighting2d.draws(via=(NAURU[0] - 1.5, NAURU[1])); L.fc_wind = base; e = dict(first_leg_kt=k1, second_leg=f"{d2} deg {k2} kt")
        for s, p in (("ontario", L.OBJ["ontario"]), ("steamer", L.OBJ["steamer"])):
            d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = (gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180
            e[s] = int(np.sum((d < 12) & (np.abs(rel) < 45)))
            e[s + "_and_on_line_by_1918"] = int(np.sum((d < 12) & (np.abs(rel) < 45) & (R["t_cross"] <= 19.3)))
        out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "check_r46.json"), "w"), indent=1)
