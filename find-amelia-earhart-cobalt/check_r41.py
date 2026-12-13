#!/usr/bin/env python3
"""Re-run of R41 (Sky), first case: aim 90 nm south of Nauru with the forecast belief of R25
(lateral.fc_wind as shipped: ESE 13.5 kt west of 165 E, ENE 18 kt east of it), test at 1030 GMT exactly,
ship within 12 nm and within 45 deg of the aircraft's heading. The second case of R41 (ESE 25 kt to
165.38 E, then 20 kt from 78.75 deg) is the last row of check_r46.py."""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import NAURU
from common import *

L.rng = np.random.default_rng(157337); R = sighting2d.draws(via=(NAURU[0] - 1.5, NAURU[1])); e = {}
for s, p in (("ontario", L.OBJ["ontario"]), ("steamer", L.OBJ["steamer"])):
    d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = (gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180
    hit = (d < 12) & (np.abs(rel) < 45); e[s] = int(hit.sum()); e[s + "_and_on_line_by_1918"] = int((hit & (R["t_cross"] <= 19.3)).sum())
print(json.dumps(e)); json.dump(e, open(os.path.join(L.O, "check_r41.json"), "w"), indent=1)
