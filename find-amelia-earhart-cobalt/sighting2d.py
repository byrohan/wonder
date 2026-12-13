#!/usr/bin/env python3
"""The 1030 GMT sighting in two dimensions with a night-visibility gate.

Unknowns: when the aircraft was at the Nukumanu position (0530-0718 GMT, uniform) and its true airspeed
(133 +/- 7 kt, steady). The aircraft is flown through the 20CRv3 wind by lateral.py (forecast-wind
steering, one star fix). A ship counts as "sighted" if the aircraft passes within R nm of it
(R = 6 nm ordinary navigation lights, 12 nm deck lights, see visibility.py; 35 nm for comparison)
with the closest pass between 1015 and 1115 GMT (seen "ahead" about 1030, passed afterwards).
Writes out/sighting2d.json"""
import os, json
import numpy as np
import lateral

O = lateral.O; T0 = np.arange(5.5, 7.31, 0.1)

def draws(via=None, **kw):
    rows = {k: [] for k in ("tas", "dtas", "t0", "t_cross", "along", "cpa_o", "cpa_s", "tc_o", "tc_s", "s_lat", "s_lon", "s_hdg")}
    for t0 in T0:
        d = lateral.run("forecast/fix", t0=float(t0), tas_mu=133.0, tas_sd=7.0, detail=True, via=via, **kw)
        rows["tas"].append(d["tas"]); rows["dtas"].append(d["dtas"]); rows["s_lat"].append(d["snap"]["lat"]); rows["s_lon"].append(d["snap"]["lon"]); rows["s_hdg"].append(d["snap"]["hdg"]); rows["t0"].append(np.full(lateral.N, t0)); rows["t_cross"].append(d["t_cross"]); rows["along"].append(d["along"])
        rows["cpa_o"].append(d["cpa"]["ontario"]); rows["cpa_s"].append(d["cpa"]["steamer"]); rows["tc_o"].append(d["t_cpa"]["ontario"]); rows["tc_s"].append(d["t_cpa"]["steamer"])
    return {k: np.concatenate(v) for k, v in rows.items()}

def main():
    R = draws(); n = len(R["tas"])
    q = lambda x: [round(float(z), 2) for z in np.nanpercentile(x, [5, 50, 95])]
    hhmm = lambda h: "%02d%02d" % (int(h), round((h - int(h)) * 60) % 60)
    out = dict(draws=n, prior="position time uniform 0530-0718 GMT; TAS normal(133, 7) kt; forecast-wind steering with one star fix", gates=[])
    on_time = R["t_cross"] <= 19.3
    out["prior_share_on_line_by_1918"] = round(float(on_time.mean()), 4)
    for rad in (6, 12, 35):
        for ship, c, tc in (("ontario", R["cpa_o"], R["tc_o"]), ("steamer", R["cpa_s"], R["tc_s"])):
            g = (c < rad) & (tc >= 10.25) & (tc <= 11.25)
            e = dict(ship=ship, radius_nm=rad, share_of_draws=round(float(g.mean()), 5), n=int(g.sum()))
            if g.sum() >= 30:
                e.update(tas_kt=q(R["tas"][g]), at_nukumanu_position_gmt_h=q(R["t0"][g]), reaches_line_gmt_h=q(R["t_cross"][g]),
                         reaches_line_gmt=hhmm(float(np.nanmedian(R["t_cross"][g]))), nm_along_line_plus_NNW=q(R["along"][g]),
                         share_on_line_by_1918=round(float(np.nanmean(R["t_cross"][g] <= 19.3)), 4))
            out["gates"].append(e); print(json.dumps(e))
        a, b = out["gates"][-2]["share_of_draws"], out["gates"][-1]["share_of_draws"]
        print("   radius", rad, "odds Ontario : steamer =", round(a / b, 1) if b else "inf")
        out[f"odds_ontario_to_steamer_at_{rad}nm"] = round(a / b, 1) if b else None
    # the on-time flights: where are the ships when they pass?
    g = on_time
    out["on_time_flights"] = dict(share=round(float(g.mean()), 4), pass_ontario_gmt_h=q(R["tc_o"][g]), pass_ontario_nm=q(R["cpa_o"][g]),
                                  pass_steamer_gmt_h=q(R["tc_s"][g]), pass_steamer_nm=q(R["cpa_s"][g]),
                                  share_within_12nm_of_ontario=round(float(np.mean(R["cpa_o"][g] < 12)), 4), share_within_12nm_of_steamer=round(float(np.mean(R["cpa_s"][g] < 12)), 4))
    print(json.dumps(out["on_time_flights"]))
    json.dump(out, open(os.path.join(O, "sighting2d%s.json" % ("_r54" if os.environ.get("STEAMER_POS") == "r54" else "")), "w"), indent=1)

if __name__ == "__main__":
    main()
