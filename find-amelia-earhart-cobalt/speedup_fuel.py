#!/usr/bin/env python3
"""What each reading of the sighting costs in fuel once the airspeed may change after 1030 GMT.

Same draws as speedup.py (best-evidence winds, airspeed change N(+5, 10) kt after 1030), plus the fuel
model of flight.py with the power-law scaling applied separately before and after 1030 GMT.
Groups: flights that pass a ship within 12 nm at 1015-1115 GMT and meet the 157/337 line 1842-1918 GMT.
Aim points: 120 nm south of Nauru (where Ontario passes are common) and 60 nm south (both ships).
Reports fuel left at 1912 GMT, when the tanks run dry, the share still airborne at 2013 GMT, and the
share that could reach Gardner (352 nm SSE of Howland) leaving the line at 2015 GMT at the same airspeed
(no wind component along the line assumed; no low-level fuel penalty, unlike endgame.py).
Writes out/speedup_fuel.json"""
import os, json
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU
from flight import schedule_gal, g

base = L.fc_wind; out = []; q = lambda x: [round(float(z), 2) for z in np.nanpercentile(x, [5, 25, 50, 75, 95])] if len(x) >= 30 else None
frng = np.random.default_rng(1912)
for S in (120, 60):
    L.fc_wind = belief(67.5, 18.0); L.rng = np.random.default_rng(157337)
    R = sighting2d.draws(via=(NAURU[0] - S / 60.0, NAURU[1]), v_bias=-3.3, speedup_mu=5.0, speedup_sd=10.0); L.fc_wind = base; n = len(R["tas"])
    v0 = frng.normal(130, 3, n); k = frng.uniform(0.30, 0.50, n); m = frng.lognormal(0, 0.05, n); fuel0 = np.minimum(frng.normal(1100, 15, n), 1151.0)
    s1 = g(R["tas"] / v0, k) * m; s2 = g((R["tas"] + R["dtas"]) / v0, k) * m
    used_1030 = 100.0 * m + s1 * schedule_gal(np.full(n, 10.5), 1.0)
    left_1912 = fuel0 - used_1030 - s2 * (schedule_gal(np.full(n, 19.2), 1.0) - schedule_gal(np.full(n, 10.5), 1.0))
    t_dry = 10.5 + (fuel0 - used_1030) / (38.0 * s2)                      # the schedule is 38 gph after hour 10
    on = (R["t_cross"] >= 18.7) & (R["t_cross"] <= 19.3)
    for s in ("ontario", "steamer"):
        b = (R["cpa_" + s[0]] < 12) & (R["tc_" + s[0]] >= 10.25) & (R["tc_" + s[0]] <= 11.25) & on
        e = dict(aim=f"{S} nm south of Nauru", ship=s, flights=int(b.sum()), tas_before_kt=q(R["tas"][b]), speed_change_kt=q(R["dtas"][b]), fuel_left_at_1912_gal=q(left_1912[b]),
                 tanks_dry_gmt_h=q(t_dry[b]), share_airborne_at_2013=round(float(np.mean(t_dry[b] > 20.22)), 3) if b.sum() else None,
                 tanks_dry_gmt_h_given_airborne_2013=q(t_dry[b & (t_dry > 20.22)]),
                 share_reaching_gardner_leaving_2015=round(float(np.mean((20.25 + (352.0 + R["along"][b]) / (R["tas"][b] + R["dtas"][b]) <= t_dry[b]))), 3) if b.sum() else None,
                 share_dry_before_2100=round(float(np.mean(t_dry[b] < 21.0)), 3) if b.sum() else None, share_dry_after_2200=round(float(np.mean(t_dry[b] > 22.0)), 3) if b.sum() else None)
        out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "speedup_fuel%s.json" % ("_r54" if os.environ.get("STEAMER_POS") == "r54" else "")), "w"), indent=1)
