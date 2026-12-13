#!/usr/bin/env python3
"""Forward test of the 1030 GMT ship sighting.  Fly the aircraft from Lae at ONE steady cruise airspeed
(prior: normal 133 +/- 6 kt true) through the 20CRv3 headwinds (mean +/- ensemble spread) and ask, for each draw:
  E_O  was USS Ontario 0-35 nm ahead at 1030 GMT?
  E_S  was the Nauru steamer 0-35 nm ahead (along track) at 1030 GMT?
  A    did the aircraft reach the sun line through Howland between 1854 and 1918 GMT ("we must be on you", 1912)?
  F    did it pass the position radioed at 0718 GMT within 15 minutes of 0718?
Then: which combinations can happen together, and where is the aircraft at 1912 and 2013 GMT in each case?
Along-track only: the steamer lay ~60 nm north of the direct track, which this test does not penalise.
Run winds.py and ships.py first.  Writes out/sighting_forward.json"""
import os, json
import numpy as np, pandas as pd
from common import *

HERE = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(HERE, "out")
rng = np.random.default_rng(10301937); N = 2_000_000

def main(tas_mean=133.0, tas_sd=6.0, label="base"):
    df = pd.read_csv(os.path.join(O, "winds_along_route.csv"))
    steamer = json.load(open(os.path.join(O, "ships_summary.json")))["nauru_ship"]["pos_1030_2jul"]; steamer = (steamer["lat"], steamer["lon"])
    lae, how = PLACES["Lae"], PLACES["Howland"]
    x_fix = float(gc_dist(*lae, *P0718_DM)); D = x_fix + float(gc_dist(*P0718_DM, *how))
    x_O = x_fix + float(gc_dist(*P0718_DM, *ONTARIO)); x_S = x_fix + float(gc_dist(*P0718_DM, *steamer))
    # headwind as a function of along-track distance (cumulative), from the 20CRv3 table
    xs = np.cumsum(df.seg_nm.values) - df.seg_nm.values / 2; hw = df.headwind.bfill().ffill().values   # first point (surface) lies below the 1000 hPa level
    T = rng.normal(tas_mean, tas_sd, N); eps = rng.normal(0, float(df.sd_head.mean()), N)
    climb = rng.uniform(105, 125, N); detour = rng.uniform(0, 30, N)
    # integrate along track on a coarse grid of the wind profile (20 nm steps) - time to reach each distance
    grid = np.arange(0, D + 60, 20.0); hwg = np.interp(grid, xs, hw)
    t = np.zeros(N); x_at = {}; t_at = {}
    marks = {"fix": x_fix, "O": x_O, "S": x_S, "H": D}
    pos_1030 = np.full(N, np.nan); pos_1912 = np.full(N, np.nan); pos_2013 = np.full(N, np.nan)
    for i in range(len(grid) - 1):
        gs1 = np.where(t < 1.0, climb, T) - (hwg[i] + eps)
        dt = 20.0 / gs1; t_new = t + dt
        for name, xm in marks.items():
            if grid[i] <= xm < grid[i + 1]: t_at[name] = t + (xm - grid[i]) / gs1
        for arr, tt in ((pos_1030, 10.5), (pos_1912, 19.2), (pos_2013, 20.22)):
            hit = (t <= tt) & (t_new > tt); arr[hit] = grid[i] + (tt - t[hit]) * gs1[hit]
        t = t_new
    for arr in (pos_1030, pos_1912, pos_2013): arr -= detour          # distance made good along the direct route
    for name in t_at: t_at[name] = t_at[name] + detour / (T - 18.0)
    E_O = (pos_1030 >= x_O - 35) & (pos_1030 <= x_O); E_S = (pos_1030 >= x_S - 35) & (pos_1030 <= x_S)
    A = (t_at["H"] >= 18.9) & (t_at["H"] <= 19.3); F = np.abs(t_at["fix"] - 7.3) <= 0.25
    q = lambda v: [round(float(z), 1) for z in np.nanpercentile(v, [5, 50, 95])]
    def block(mask):
        return dict(p=round(float(mask.mean()), 4), cruise_tas_kt=q(T[mask]) if mask.any() else None,
                    passes_0718_position_at_gmt_h=q(t_at["fix"][mask]) if mask.any() else None,
                    reaches_howland_line_at_gmt_h=q(t_at["H"][mask]) if mask.any() else None,
                    nm_short_of_howland_line_at_1912=q(D - pos_1912[mask]) if mask.any() else None,
                    nm_short_of_howland_line_at_2013=q(D - pos_2013[mask]) if mask.any() else None)
    out = dict(label=label, prior_cruise_tas_kt=[tas_mean, tas_sd], along_track_nm=dict(fix_0718=round(x_fix), ontario=round(x_O), steamer=round(x_S), howland=round(D)),
               ontario_ahead_at_1030=block(E_O), steamer_ahead_at_1030=block(E_S), on_howland_line_1854_1918=block(A), passes_0718_position_on_time=block(F),
               joint=dict(ontario_and_howland_on_time=round(float((E_O & A).mean()), 5), steamer_and_howland_on_time=round(float((E_S & A).mean()), 5),
                          ontario_and_fix_on_time=round(float((E_O & F).mean()), 5), steamer_and_fix_on_time=round(float((E_S & F).mean()), 5),
                          fix_on_time_and_howland_on_time=round(float((F & A).mean()), 5),
                          p_howland_on_time_given_ontario=round(float((E_O & A).sum() / max(E_O.sum(), 1)), 4), p_howland_on_time_given_steamer=round(float((E_S & A).sum() / max(E_S.sum(), 1)), 4),
                          p_fix_on_time_given_ontario=round(float((E_O & F).sum() / max(E_O.sum(), 1)), 4), p_fix_on_time_given_steamer=round(float((E_S & F).sum() / max(E_S.sum(), 1)), 4)))
    return out

if __name__ == "__main__":
    res = [main(), main(133.0, 12.0, "wide airspeed prior (sd 12 kt)"), main(138.0, 6.0, "faster prior (138 +/- 6 kt)")]
    json.dump(res, open(os.path.join(O, "sighting_forward.json"), "w"), indent=1)
    print(json.dumps(res[0], indent=1))
    for r in res[1:]: print(r["label"], json.dumps(r["joint"]))
