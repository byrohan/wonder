#!/usr/bin/env python3
"""A 'best evidence' case for the 2-D model, using what the other checks found:
  * true wind: 20CRv3 with 3.3 kt taken off the northward component (Nauru balloon R28; Ontario and
    Itasca bridge logs, bridge_logs.py);
  * believed wind west of Ontario: ESE at the 23 kt Earhart herself reported at 0718 GMT;
  * believed wind east of Ontario: ENE 18 kt (pre-flight forecast) or E by N 20 kt (take-off message).
For the direct track and for tracks aimed 60/90/120 nm south of Nauru: where the aircraft meets the
157/337 line, when, and how often it passes within 12 nm of each ship at 1015-1115 GMT.
Writes out/best_evidence.json"""
import os, json
import numpy as np
import lateral as L, sighting2d

NAURU = (-(32/60), 166 + 55/60); base = L.fc_wind
def belief(deg2, kt2, kt1=23.0):
    def f(lon):
        w = lon < 165.38; d = np.where(w, 112.5, deg2); s = np.where(w, kt1, kt2)
        return -s * np.sin(np.radians(d)), -s * np.cos(np.radians(d))
    return f
def main():
    out = []; q = lambda x: [round(float(z), 1) for z in np.nanpercentile(x, [5, 50, 95])] if len(x) >= 30 else None
    for bname, fc in (("ESE 23 then ENE 18", belief(67.5, 18.0)), ("ESE 23 then E by N 20", belief(78.75, 20.0))):
        for S in (None, 120, 90, 60):
            L.fc_wind = fc; L.rng = np.random.default_rng(157337)
            via = None if S is None else (NAURU[0] - S / 60.0, NAURU[1]); R = sighting2d.draws(via=via, v_bias=-3.3); L.fc_wind = base
            g = {s: (R["cpa_" + s[0]] < 12) & (R["tc_" + s[0]] >= 10.25) & (R["tc_" + s[0]] <= 11.25) for s in ("ontario", "steamer")}
            ok = ~np.isnan(R["along"]); on = R["t_cross"] <= 19.3
            e = dict(belief=bname, aim="direct" if S is None else f"{S} nm south of Nauru", nm_along_line_plus_NNW=q(R["along"][ok]), share_NNW=round(float(np.mean(R["along"][ok] > 0)), 3),
                     share_within_20nm_of_howland=round(float(np.mean(np.abs(R["along"][ok]) < 20)), 3), share_passing_ontario=round(float(g["ontario"].mean()), 4), share_passing_steamer=round(float(g["steamer"].mean()), 4),
                     on_time_draws_nm_along_line=q(R["along"][ok & on]), ontario_draws_meet_line_gmt_h=q(R["t_cross"][g["ontario"]]), steamer_draws_meet_line_gmt_h=q(R["t_cross"][g["steamer"]]))
            out.append(e); print(json.dumps(e), flush=True)
    json.dump(out, open(os.path.join(L.O, "best_evidence.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
