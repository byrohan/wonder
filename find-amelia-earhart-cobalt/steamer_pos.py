#!/usr/bin/env python3
"""Does the steamer's corrected 1030 GMT position change the sighting test? R54 read the ship's own course
and speed (340 deg, 11 kt) off the logbook cards, which puts it at 1.5154 S 167.1427 E (60 nm from Nauru)
instead of the 1.67 S 167.28 E (72 nm) used in R27/R36/R44/R51. Re-runs the pass shares (within 12 nm at
1015-1115 GMT) for the old and the new position, under the take-off-forecast belief of R25 and under the
best-evidence case of R51. Writes out/steamer_pos.json"""
import json, os
import numpy as np
import lateral as L, sighting2d
from best_evidence import belief, NAURU

NEW = (-1.5154, 167.1427); OLD = L.OBJ["steamer"]; base = L.fc_wind; out = []
for cname, fc, vb in (("forecast belief of R25, reanalysis wind", base, 0.0), ("best evidence (R51): believed ESE 23 then ENE 18, wind corrected", belief(67.5, 18.0), -3.3)):
    for S in (90, 60):
        for pname, pos in (("new", NEW),):   # old-position shares: out/telegram.json and out/best_evidence.json
            L.OBJ["steamer"] = pos; L.fc_wind = fc; L.rng = np.random.default_rng(157337)
            R = sighting2d.draws(via=(NAURU[0] - S / 60.0, NAURU[1]), v_bias=vb); L.fc_wind = base; L.OBJ["steamer"] = OLD
            e = dict(case=cname, aim_nm_south_of_nauru=S, steamer_position=pname)
            for s in ("ontario", "steamer"):
                gate = (R["cpa_" + s[0]] < 12) & (R["tc_" + s[0]] >= 10.25) & (R["tc_" + s[0]] <= 11.25)
                e[s] = round(float(gate.mean()), 4); e[s + "_and_on_line_by_1918"] = round(float((gate & (R["t_cross"] <= 19.3)).mean()), 4)
            out.append(e); print(json.dumps(e), flush=True)
json.dump(out, open(os.path.join(L.O, "steamer_pos.json"), "w"), indent=1)
