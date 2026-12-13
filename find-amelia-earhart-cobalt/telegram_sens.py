#!/usr/bin/env python3
"""Sensitivity of the Nauru-track result (telegram.py): does it survive other reasonable choices?
Cases: the reanalysis wind 3 kt less northward (R28); the forecast radioed after take-off (R30);
the 0718 position read as decimal degrees (4.33 S 159.70 E); a sighting 12 minutes earlier
(her schedule was a quarter past the hour, so the call may have been at 1018 GMT); a 6 nm light range.
For each: share of draws passing each ship inside the range in the time window, and when the
steamer draws meet the 157/337 line. Writes out/telegram_sens.json"""
import os, json
import numpy as np
import lateral as L, sighting2d
from check_r30 import takeoff
from common import *

NAURU = (-(32/60), 166 + 55/60); base_fc = L.fc_wind; out = []
def case(name, S, win=(10.25, 11.25), rad=12.0, fc=None, **kw):
    L.fc_wind = fc or base_fc; L.rng = np.random.default_rng(157337)
    via = None if S is None else (NAURU[0] - S / 60.0, NAURU[1]); R = sighting2d.draws(via=via, **kw); L.fc_wind = base_fc
    g = {s: (R["cpa_" + s[0]] < rad) & (R["tc_" + s[0]] >= win[0]) & (R["tc_" + s[0]] <= win[1]) for s in ("ontario", "steamer")}
    q = lambda x: [round(float(z), 2) for z in np.nanpercentile(x, [5, 50, 95])] if len(x) >= 30 else None
    e = dict(case=name, aim="direct" if S is None else f"{S} nm south of Nauru", share_passing_ontario=round(float(g["ontario"].mean()), 4), share_passing_steamer=round(float(g["steamer"].mean()), 4),
             steamer_draws_meet_line_gmt_h=q(R["t_cross"][g["steamer"]]), steamer_draws_on_line_by_1918=round(float(np.nanmean(R["t_cross"][g["steamer"]] <= 19.3)), 3) if g["steamer"].sum() >= 30 else None,
             steamer_draws_nm_along_line_plus_NNW=q(R["along"][g["steamer"]]), ontario_draws_meet_line_gmt_h=q(R["t_cross"][g["ontario"]]))
    out.append(e); print(json.dumps(e), flush=True)
for S in (None, 90):
    case("base (as telegram.py, seed reset)", S)
    case("wind 3 kt less northward", S, v_bias=-3.0)
    case("take-off forecast, second leg E by N", S, fc=takeoff(78.75))
    case("0718 position read as decimal degrees", S, start=P0718_DEC)
    case("sighting window 1003-1103 GMT", S, win=(10.05, 11.05))
    case("light range 6 nm", S, rad=6.0)
json.dump(out, open(os.path.join(L.O, "telegram_sens.json"), "w"), indent=1)
