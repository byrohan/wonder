#!/usr/bin/env python3
"""Completes steamer_pos.py: with the steamer at the R54 position, which aim point south of Nauru gives
the most steamer sightings (within 12 nm at 1015-1115 GMT), and where and when do those flights meet the
157/337 line? Forecast belief of R25, reanalysis wind, steady airspeed. Writes out/steamer_aims.json"""
import json, os
import numpy as np
os.environ["STEAMER_POS"] = "r54"
import lateral as L, sighting2d
from best_evidence import NAURU

out = []; q = lambda x: [round(float(z), 1) for z in np.nanpercentile(x, [5, 50, 95])] if len(x) >= 30 else None
for S in (75, 45, 30):
    L.rng = np.random.default_rng(157337); R = sighting2d.draws(via=(NAURU[0] - S / 60.0, NAURU[1])); e = dict(aim_nm_south_of_nauru=S)
    for s in ("ontario", "steamer"):
        gate = (R["cpa_" + s[0]] < 12) & (R["tc_" + s[0]] >= 10.25) & (R["tc_" + s[0]] <= 11.25)
        e[s] = round(float(gate.mean()), 4)
        if s == "steamer": e.update(steamer_and_on_line_by_1918=round(float((gate & (R["t_cross"] <= 19.3)).mean()), 4), steamer_draws_meet_line_gmt_h=q(R["t_cross"][gate]),
                                    steamer_draws_nm_along_line_plus_NNW=q(R["along"][gate]), steamer_draws_tas_kt=q(R["tas"][gate]), steamer_draws_position_time_gmt_h=q(R["t0"][gate]))
    out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "steamer_aims.json"), "w"), indent=1)
