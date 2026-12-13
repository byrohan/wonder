#!/usr/bin/env python3
"""How much water on the reef turns a wheels-down landing into a nose-over?

Sections 13 and 14 leave one door open: a landing in shallow water. For the Gardner account the aircraft must
then stand on its wheels with at least one propeller clear, because the radio needs an engine to keep the
battery up. This is an order-of-magnitude estimate, not a measurement. A tailwheel aircraft tips onto its nose
when the drag on the main wheels, acting below the centre of gravity, outweighs the weight acting behind the
wheels plus whatever tail-down force the elevator can give.

  water drag on two wheels  D = 2 * 0.5 * rho * Cd * (b * h) * v^2      (b tyre width, h water depth)
  nose-over when            D * z_cg > W * x_cg + L_tail * arm

Every input is drawn from a range (below); the output is the water depth at which the aircraft noses over at
touchdown speed, and at half that speed. Then the depths the radio-consistent arrivals of strength.py meet are
set against it. Writes out/noseover.json"""
import os, json
import numpy as np

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    rng = np.random.default_rng(10); n = 200000; rho = 1025.0
    mass = rng.uniform(3200, 3700, n)                 # kg: Lockheed 10E, nearly empty of fuel, two crew (empty weight about 3,200 kg)
    b = rng.uniform(0.30, 0.38, n)                    # m: main tyre width (35 x 15-6 tyres are 15 in wide; the wetted width is less)
    cd = rng.uniform(0.6, 1.0, n)                     # displacement-drag coefficient of a wheel in standing water
    zcg = rng.uniform(1.3, 1.7, n)                    # m: centre of gravity above the ground
    xcg = rng.uniform(0.4, 0.9, n)                    # m: centre of gravity behind the main wheel contact point
    arm = rng.uniform(5.5, 6.5, n)                    # m: tailplane behind the main wheels
    v_td = rng.uniform(26, 31, n)                     # m/s: touchdown, 50-60 kt
    out = dict(inputs="mass 3200-3700 kg; tyre width 0.30-0.38 m; Cd 0.6-1.0; CG height 1.3-1.7 m; CG 0.4-0.9 m behind the wheels; tail arm 5.5-6.5 m; touchdown 50-60 kt; tail-down force up to 15% of weight at touchdown, falling with speed squared", cases={})
    for label, frac in (("at touchdown speed", 1.0), ("at half touchdown speed", 0.5)):
        v = v_td * frac; ltail = rng.uniform(0.0, 0.15, n) * mass * 9.81 * frac ** 2; h = (mass * 9.81 * xcg + ltail * arm) / (zcg * rho * cd * b * v ** 2)
        out["cases"][label] = dict(depth_m_p5_p25_p50_p75_p95=[round(float(x), 3) for x in np.percentile(h, [5, 25, 50, 75, 95])]); print(label, out["cases"][label])
    h_td = (mass * 9.81 * xcg + rng.uniform(0.0, 0.15, n) * mass * 9.81 * arm) / (zcg * rho * cd * b * v_td ** 2); out["share_of_draws_nosing_over_at_touchdown_in"] = {f"{d:.2f} m": round(float((h_td < d).mean()), 3) for d in (0.03, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)}; print(out["share_of_draws_nosing_over_at_touchdown_in"])
    s = json.load(open(os.path.join(O, "strength.json")))["rules"]; out["water_met"] = {}
    for rule, e in s.items():
        t = e["tests"]["closer at 2013 than at 1815 (strength 5 against strength 4)"]; out["water_met"][rule] = dict(median_depth_m=[t["kanton_trend_back_to_1937"]["median_depth_m"], t["no_sea_level_change"]["median_depth_m"]], over_36_combinations=t["over_36_combinations"]["median_depth_m_min_max"])
    print(out["water_met"]); json.dump(out, open(os.path.join(O, "noseover.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
