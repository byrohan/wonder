#!/usr/bin/env python3
"""Re-run of R49 (Sky): the crew starts with the belief ESE 13.5 kt then ENE 18 kt (split at 165.38 E);
at 0718 GMT the believed wind for the rest of the first sector becomes 23 kt from a trial direction
(90, 100, 105 or 112.5 deg). True wind unchanged. Aim 90 nm south of Nauru; test at 1030 GMT exactly,
ship within 12 nm and within 45 deg of the heading. Counts out of 380,000 draws."""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import NAURU
from common import *

base = L.fc_wind; out = []
def belief(deg):
    def f(lon):
        w = lon < 165.38; late = L.NOW >= 7.3
        d = np.where(w, deg if late else 112.5, 67.5); s = np.where(w, 23.0 if late else 13.5, 18.0)
        return -s * np.sin(np.radians(d)), -s * np.cos(np.radians(d))
    return f
for deg in (90.0, 100.0, 105.0, 112.5):
    L.fc_wind = belief(deg); L.rng = np.random.default_rng(157337); R = sighting2d.draws(via=(NAURU[0] - 1.5, NAURU[1])); L.fc_wind = base; e = dict(believed_from_deg=deg)
    for s, p in (("ontario", L.OBJ["ontario"]), ("steamer", L.OBJ["steamer"])):
        d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = (gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180
        e[s] = int(np.sum((d < 12) & (np.abs(rel) < 45)))
    out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "check_r49.json"), "w"), indent=1)
