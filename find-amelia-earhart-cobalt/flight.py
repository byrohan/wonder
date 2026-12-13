#!/usr/bin/env python3
"""Monte Carlo of airspeed and fuel on the Lae -> Howland flight under the 20CRv3 winds.

Question: given the reconstructed headwinds, what true airspeed did it take to be on the Howland sun line
when Earhart said "we must be on you" (1912 GMT), what did that cost in fuel, and when would the tanks run dry?
Could the aircraft then still fly ~350 nm down the 157/337 line to Gardner Island (Nikumaroro)?

Inputs (all sampled, see PRIORS): headwind = 20CRv3 ensemble mean along the track +/- ensemble spread;
Kelly Johnson's long-range power schedule (100 gph first hour, then 60/51/43 gph for 3 h each, 38 gph after)
delivering ~130 kt (150 mph) true; fuel flow scaled with speed by a parasite+induced power law.
Run winds.py first. Writes out/flight_summary.json, out/flight_fuel.png
"""
import os, json
import numpy as np, pandas as pd
from common import *

HERE = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(HERE, "out")
rng = np.random.default_rng(19370702)
N = 400_000

PRIORS = dict(
    fuel_gal=("normal, sd 15, capped at 1151", 1100.0),      # Chater report: 1,100 US gal aboard at Lae
    v0_kt=("normal, sd 3", 130.0),                           # speed the Johnson schedule delivers (150 mph)
    induced_fraction=("uniform", 0.30, 0.50),                # share of cruise power that is induced drag
    mixture_factor=("lognormal sd", 0.05),                   # leaning / engine condition scatter on fuel flow
    headwind_sd_kt=("normal, fully correlated along route", None),  # filled from 20CRv3 spread
    detour_nm=("uniform", 0.0, 30.0),                        # extra distance for weather deviations
    climb_tas_kt=("uniform", 105.0, 125.0),                  # first hour, heavy
    arrive_h=("uniform", 18.9, 19.2),                        # GMT hour the DR position reached the Howland line
    along_track_err_nm=("normal sd", 12.0),                  # true minus believed position along track at that time
    low_level_factor=("uniform", 0.95, 1.15),                # fuel-flow factor while searching at 1,000 ft
)

def schedule_gal(t, scale):
    """Cruise fuel used (gal) between hour 1 and hour t on the Johnson schedule, multiplied by scale."""
    edges = np.array([1.0, 4.0, 7.0, 10.0]); rates = np.array([60.0, 51.0, 43.0, 38.0])
    used = np.zeros_like(t)
    for i in range(4):
        hi = edges[i + 1] if i < 3 else np.inf
        used += rates[i] * np.clip(np.minimum(t, hi) - edges[i], 0, None)
    return used * scale

def g(r, k):   # fuel-flow ratio at speed ratio r: parasite power ~ V^3, induced ~ 1/V
    return (1 - k) * r ** 3 + k / r

def run(wind_shift_kt=0.0, sd_scale=1.0, label="base"):
    df = pd.read_csv(os.path.join(O, "winds_along_route.csv"))
    cruise = df[df.gmt >= 1.0]; climb = df[df.gmt < 1.0]
    hw_cruise = float(np.average(cruise.headwind, weights=cruise.seg_nm / cruise.gs))   # time-weighted
    hw_climb = float(climb.headwind.mean()); hw_sd = float(cruise.sd_head.mean()) * sd_scale
    lae, how = PLACES["Lae"], PLACES["Howland"]
    D0 = float(gc_dist(*lae, *P0718_DM) + gc_dist(*P0718_DM, *how))
    eps = rng.normal(0, hw_sd, N) + wind_shift_kt
    D = D0 + rng.uniform(0, 30, N) + rng.normal(0, 12, N)
    t_arr = rng.uniform(18.9, 19.2, N)
    d1 = (rng.uniform(105, 125, N) - (hw_climb + eps)) * 1.0
    V = (D - d1) / (t_arr - 1.0) + hw_cruise + eps                    # required cruise TAS
    v0 = rng.normal(130, 3, N); k = rng.uniform(0.30, 0.50, N); m = rng.lognormal(0, 0.05, N)
    scale = g(V / v0, k) * m
    fuel0 = np.minimum(rng.normal(1100, 15, N), 1151.0)
    used = 100.0 * m + schedule_gal(t_arr, scale)
    left = fuel0 - used
    flow_low = 38.0 * m * rng.uniform(0.95, 1.15, N)
    t_dry = t_arr + left / flow_low
    t_dry = np.where(left <= 0, t_arr, t_dry)
    alive = t_dry > 20.22                                             # she was still transmitting at 2013 GMT
    q = lambda x, w=None: [round(float(v), 2) for v in np.percentile(x if w is None else x[w], [5, 25, 50, 75, 95])]
    res = dict(label=label, headwind_cruise_mean_kt=round(hw_cruise + wind_shift_kt, 1), headwind_sd_kt=round(hw_sd, 1), route_nm=round(D0, 1),
               tas_required_kt_p5_25_50_75_95=q(V), fuel_left_at_arrival_gal=q(left),
               p_airborne_at_2013=round(float(alive.mean()), 3),
               tanks_dry_gmt_h_given_airborne_2013=q(t_dry, alive))
    # arrival time if she had simply flown the planned 130 kt
    t_plan = 1.0 + (D - d1) / (v0 - hw_cruise - eps)
    res["arrival_gmt_h_if_flown_at_planned_speed"] = q(t_plan)
    res["p_arrive_by_1912_at_planned_speed"] = round(float((t_plan <= 19.2).mean()), 3)
    # Gardner: leave a point on the 157/337 line (offset s nm SSE of Howland) between 2015 and 2030 GMT
    gard = PLACES["Gardner (Nikumaroro)"]
    wlow = json.load(open(os.path.join(O, "winds_summary.json")))["howland_winds"]
    w = [x for x in wlow if x["alt_ft"] == 1000 and x["gmt"] == 21][0]
    reach = {}
    for s in (-100, -50, 0, 50, 100):
        p = gc_dest(how[0], how[1], 157.0 if s >= 0 else 337.0, abs(s))
        dist = float(gc_dist(float(p[0]), float(p[1]), *gard)); crs = np.radians(float(gc_bearing(float(p[0]), float(p[1]), *gard)))
        uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, N); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, N)
        tail = uu * np.sin(crs) + vv * np.cos(crs); cross = uu * np.cos(crs) - vv * np.sin(crs)
        tas = rng.uniform(120, 135, N)
        gs = np.sqrt(np.clip(tas ** 2 - cross ** 2, 1, None)) + tail
        t_need = rng.uniform(20.25, 20.5, N) + dist / gs
        reach[f"start {s:+d} nm along line (SSE +)"] = dict(dist_nm=round(dist), flight_h_median=round(float(np.median(dist / gs)), 2),
                                                           p_reach_given_airborne_2013=round(float((t_dry[alive] >= t_need[alive]).mean()), 3))
    res["gardner"] = reach
    return res, (V, left, t_dry, alive)

def main():
    out = dict(priors=PRIORS, n=N)
    base, arr = run()
    out["base"] = base
    out["sensitivity"] = [run(-5.0, 1.0, "20CRv3 headwind 5 kt too strong")[0], run(+5.0, 1.0, "20CRv3 headwind 5 kt too weak")[0],
                          run(0.0, 1.5, "ensemble spread inflated 1.5x")[0]]
    json.dump(out, open(os.path.join(O, "flight_summary.json"), "w"), indent=1)
    print(json.dumps(out["base"], indent=1))
    for s in out["sensitivity"]:
        print(s["label"], "| TAS", s["tas_required_kt_p5_25_50_75_95"], "| dry", s["tanks_dry_gmt_h_given_airborne_2013"], "| P(air 2013)", s["p_airborne_at_2013"],
              "| Gardner from Howland:", s["gardner"]["start +0 nm along line (SSE +)"]["p_reach_given_airborne_2013"])
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    V, left, t_dry, alive = arr
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].hist(V, bins=80, color="steelblue"); ax[0].axvline(130, color="k", ls="--"); ax[0].set_xlabel("cruise TAS needed to be on the Howland line at ~1912 GMT (kt)"); ax[0].set_title("planned speed 130 kt (dashed)", fontsize=9)
    ax[1].hist(left, bins=80, color="darkorange"); ax[1].set_xlabel("fuel left at ~1912 GMT (US gal)")
    ax[2].hist(t_dry[alive], bins=80, color="seagreen"); ax[2].axvline(20.22, color="k", ls="--"); ax[2].set_xlabel("tanks dry (GMT hour), given still airborne at 2013 GMT")
    plt.tight_layout(); plt.savefig(os.path.join(O, "flight_fuel.png"), dpi=110)

if __name__ == "__main__":
    main()
