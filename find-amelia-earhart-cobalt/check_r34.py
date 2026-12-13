#!/usr/bin/env python3
"""Re-run of R34 (Sky): direct track, forecast belief of R25; where is each ship at 1030 GMT exactly,
relative to the aircraft's heading? Counts out of 380,000 draws (my lateral.py, my own gate)."""
import json, os
import numpy as np
import lateral as L, sighting2d
from common import *

L.rng = np.random.default_rng(157337); R = sighting2d.draws(); e = {}
for s, p in (("ontario", L.OBJ["ontario"]), ("steamer", L.OBJ["steamer"])):
    d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = np.abs((gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180)
    e[s] = dict(within_12nm=int((d < 12).sum()), forward_half=int(((d < 12) & (rel < 90)).sum()), within_45deg=int(((d < 12) & (rel < 45)).sum()),
                within_45deg_and_on_line_by_1918=int(((d < 12) & (rel < 45) & (R["t_cross"] <= 19.3)).sum()))
print(json.dumps(e)); json.dump(e, open(os.path.join(L.O, "check_r34.json"), "w"), indent=1)
