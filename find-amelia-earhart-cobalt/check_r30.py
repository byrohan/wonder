#!/usr/bin/env python3
"""Own re-run of R30 (Sky): the forecast radioed after take-off (Chater report p.7: ESE 25 kt to Ontario,
then E to ENE 20 kt) in place of the Fleet Air Base forecast used in lateral.py, and the same test on
the track bent toward Nauru (telegram.py). Reports where the aircraft meets the 157/337 line
(nm from Howland, + = NNW). The random seed is reset for every case so the draws are paired."""
import json, os
import numpy as np
import lateral as L

base = L.fc_wind
def takeoff(deg):
    def f(lon):
        w = lon < 165.38; d = np.where(w, 112.5, deg); s = np.where(w, 25.0, 20.0)
        return -s * np.sin(np.radians(d)), -s * np.cos(np.radians(d))
    return f
FC = {"Fleet Air Base forecast (ESE 13.5, then ENE 18): R25": base, "take-off message, second leg ENE 20": takeoff(67.5),
      "take-off message, second leg E by N 20": takeoff(78.75), "take-off message, second leg E 20": takeoff(90.0)}
NAURU90 = (-(32/60) - 1.5, 166 + 55/60); out = []
for via_name, via in (("direct", None), ("via 90 nm south of Nauru", NAURU90)):
    for scen in ("forecast/no-fix", "forecast/fix"):
        for name, f in FC.items():
            L.fc_wind = f; L.rng = np.random.default_rng(157337)
            r, a = L.run(scen, via=via); a = a[~np.isnan(a)]
            e = dict(track=via_name, scenario=scen, forecast=name, along_5_50_95=[round(float(x), 1) for x in np.percentile(a, [5, 50, 95])],
                     share_NNW=round(float(np.mean(a > 0)), 3), share_within_20nm=round(float(np.mean(np.abs(a) < 20)), 3), share_beyond_40nm_SSE=round(float(np.mean(a < -40)), 3),
                     meets_line_gmt_h=r["crosses_line_gmt_h"][2])
            out.append(e); print(json.dumps(e))
L.fc_wind = base
json.dump(out, open(os.path.join(L.O, "check_r30.json"), "w"), indent=1)
