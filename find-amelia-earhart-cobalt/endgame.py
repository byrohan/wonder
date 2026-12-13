#!/usr/bin/env python3
"""What each reading of the 1030 GMT sighting implies for the end of the flight.

Takes the draws of sighting2d.py (time at the Nukumanu position, steady airspeed, 2-D track through
20CRv3 winds) and adds the fuel model of flight.py (Kelly Johnson schedule scaled by a
parasite + induced power law). For each group of draws: when the tanks run dry, whether the aircraft
could still reach Gardner Island (Nikumaroro) by turning SSE down the 157/337 line, and where along
the line the fuel ends if it does turn SSE.  Two departure rules: "at once" on reaching the line
(most favourable to Gardner) and "after 2013 GMT" (she was still near Howland, by her own messages).
Writes out/endgame.json"""
import os, json
import numpy as np
import sighting2d
from flight import schedule_gal, g
from common import *

O = sighting2d.O; rng = np.random.default_rng(2013)
HOW = PLACES["Howland"]; GARD = PLACES["Gardner (Nikumaroro)"]

def main():
    R = sighting2d.draws(); n = len(R["tas"]); V = R["tas"]; tc = R["t_cross"]; al = R["along"]
    v0 = rng.normal(130, 3, n); k = rng.uniform(0.30, 0.50, n); m = rng.lognormal(0, 0.05, n)
    scale = g(V / v0, k) * m; fuel0 = np.minimum(rng.normal(1100, 15, n), 1151.0)
    left = fuel0 - 100.0 * m - schedule_gal(tc, scale)                 # gallons when the aircraft meets the line
    flow = 38.0 * scale * rng.uniform(0.95, 1.15, n)                   # afterwards, low-level factor as in flight.py
    t_dry = np.where(left > 0, tc + left / flow, np.nan)               # nan: fuel gone before the line
    w = [x for x in json.load(open(os.path.join(O, "winds_summary.json")))["howland_winds"] if x["alt_ft"] == 1000 and x["gmt"] == 21][0]
    uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n)
    crs = np.radians(157.0); tail = uu * np.sin(crs) + vv * np.cos(crs); cross = uu * np.cos(crs) - vv * np.sin(crs)
    gs = np.sqrt(np.clip(V ** 2 - cross ** 2, 1, None)) + tail         # ground speed running SSE down the line
    d_gard = float(gc_dist(*HOW, *GARD)) + al                          # Gardner lies on the line within 2 deg of bearing
    q = lambda x: [round(float(z), 1) for z in np.nanpercentile(x, [5, 25, 50, 75, 95])]
    groups = {"all draws (no sighting condition)": np.ones(n, bool),
              "on the line by 1918 GMT": tc <= 19.3,
              "passes within 12 nm of Ontario 1015-1115 GMT": (R["cpa_o"] < 12) & (R["tc_o"] >= 10.25) & (R["tc_o"] <= 11.25),
              "passes within 12 nm of the steamer 1015-1115 GMT": (R["cpa_s"] < 12) & (R["tc_s"] >= 10.25) & (R["tc_s"] <= 11.25),
              "passes within 35 nm of the steamer 1015-1115 GMT": (R["cpa_s"] < 35) & (R["tc_s"] >= 10.25) & (R["tc_s"] <= 11.25)}
    out = dict(draws=n, gardner_nm_from_howland=round(float(gc_dist(*HOW, *GARD)), 1), groups=[])
    for name, sel in groups.items():
        sel = sel & ~np.isnan(tc); air = sel & (t_dry > 20.22)          # still transmitting at 2013 GMT
        e = dict(group=name, n=int(sel.sum()), tas_kt=q(V[sel]), meets_line_gmt_h=q(tc[sel]), nm_along_line_plus_NNW=q(al[sel]),
                 fuel_gal_on_meeting_line=q(left[sel]), share_airborne_at_2013=round(float(air.sum() / max(sel.sum(), 1)), 3),
                 tanks_dry_gmt_h_given_airborne_2013=q(t_dry[air]))
        for rule, t_leave in (("at once", tc), ("after 2013 GMT", np.maximum(tc, rng.uniform(20.25, 20.5, n)))):
            reach = (t_leave + d_gard / gs) <= t_dry
            end = al - gs * (t_dry - t_leave)                            # nm from Howland along the line when the fuel ends (- = SSE)
            e[f"share_reaching_gardner_leaving_{rule}"] = round(float(reach[air].mean()), 3)
            e[f"fuel_ends_nm_from_howland_SSE_negative_leaving_{rule}"] = q(end[air])
        out["groups"].append(e); print(json.dumps(e))
    json.dump(out, open(os.path.join(O, "endgame%s.json" % ("_r54" if os.environ.get("STEAMER_POS") == "r54" else "")), "w"), indent=1)

if __name__ == "__main__":
    main()
