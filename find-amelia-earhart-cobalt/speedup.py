#!/usr/bin/env python3
"""Drop the steady-airspeed assumption. After 1030 GMT the true airspeed changes by a per-flight amount
drawn from N(+5, 10) kt (lighter aircraft, or power added when behind time). Best-evidence winds as in
best_evidence.py (20CRv3 less 3.3 kt northward; believed ESE 23 kt then ENE 18 kt).
For each aim point: how many flights pass each ship within 12 nm at 1015-1115 GMT AND meet the
157/337 line between 1842 and 1918 GMT (a sun line taken by about 1907, 'we must be on you' at 1912),
and what speed change those flights needed. Writes out/speedup.json"""
import os, json
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU

base = L.fc_wind; out = []; q = lambda x: [round(float(z), 1) for z in np.nanpercentile(x, [5, 50, 95])] if len(x) >= 30 else None
for S in (None, 120, 90, 60):
    L.fc_wind = belief(67.5, 18.0); L.rng = np.random.default_rng(157337)
    via = None if S is None else (NAURU[0] - S / 60.0, NAURU[1]); R = sighting2d.draws(via=via, v_bias=-3.3, speedup_mu=5.0, speedup_sd=10.0); L.fc_wind = base
    on = (R["t_cross"] >= 18.7) & (R["t_cross"] <= 19.3); e = dict(aim="direct" if S is None else f"{S} nm south of Nauru", draws=len(on), on_line_1842_1918=int(on.sum()))
    for s in ("ontario", "steamer"):
        g = (R["cpa_" + s[0]] < 12) & (R["tc_" + s[0]] >= 10.25) & (R["tc_" + s[0]] <= 11.25); b = g & on
        e[s] = dict(passes=int(g.sum()), passes_and_on_time=int(b.sum()), tas_before_kt=q(R["tas"][b]), speed_change_kt=q(R["dtas"][b]), at_nukumanu_position_gmt_h=q(R["t0"][b]), nm_along_line_plus_NNW=q(R["along"][b]))
    out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "speedup%s.json" % ("_r54" if os.environ.get("STEAMER_POS") == "r54" else "")), "w"), indent=1)
