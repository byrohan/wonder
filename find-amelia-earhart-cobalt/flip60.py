#!/usr/bin/env python3
"""check_r46.py repeated for the track the telegram supports (aimed 60 nm south of Nauru) and the steamer
at the R54 position: does the believed first-leg wind still decide which ship fits? State at 1030 GMT
exactly, ship within 12 nm and within 45 deg of the heading; counts out of 380,000."""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU
from common import *

base = L.fc_wind; out = []; SHIPS = (("ontario", L.OBJ["ontario"]), ("steamer", (-1.5154, 167.1427)))
for k1, vb in ((13.5, 0.0), (25.0, 0.0), (13.5, -3.3), (25.0, -3.3)):          # vb: true wind made this much less northward (R28, R45)
    L.fc_wind = belief(67.5, 18.0, kt1=k1); L.rng = np.random.default_rng(157337)
    R = sighting2d.draws(via=(NAURU[0] - 1.0, NAURU[1]), v_bias=vb); L.fc_wind = base; e = dict(first_leg_kt=k1, second_leg="ENE 18 kt", wind_correction_kt=vb)
    for s, p in SHIPS:
        d = gc_dist(R["s_lat"], R["s_lon"], *p); rel = np.abs((gc_bearing(R["s_lat"], R["s_lon"], *p) - R["s_hdg"] + 180) % 360 - 180); hit = (d < 12) & (rel < 45)
        e[s] = int(hit.sum()); e[s + "_and_on_line_by_1918"] = int((hit & (R["t_cross"] <= 19.3)).sum())
    out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "flip60.json"), "w"), indent=1)
