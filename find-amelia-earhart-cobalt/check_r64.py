#!/usr/bin/env python3
"""Re-run of R64 (Butter): hold the flight draws fixed and move the steamer from the R10 position
(1 40 S 167 17 E) to the R54 position (1.525464 S 167.141931 E). Best-evidence winds of R51/R53 (believed
ESE 23 then ENE 18, wind 3.3 kt less northward), state at 1030 GMT exactly, ship within 12 nm and within
45 deg of the heading. Counts out of 380,000 for tracks aimed 30, 60 and 90 nm south of Nauru."""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU
from common import *

base = L.fc_wind; out = []
for S in (30, 60, 90):
    L.fc_wind = belief(67.5, 18.0); L.rng = np.random.default_rng(157337); R = sighting2d.draws(via=(NAURU[0] - S / 60.0, NAURU[1]), v_bias=-3.3); L.fc_wind = base; e = dict(aim_nm_south_of_nauru=S)
    for name, p in (("r10_position", (-(1 + 40 / 60), 167 + 17 / 60)), ("r54_position", (-1.525464, 167.141931))):
        d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = np.abs((gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180); e[name] = int(((d < 12) & (rel < 45)).sum())
    out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "check_r64.json"), "w"), indent=1)
