"""The last minutes: how far from the 7th arc can the aircraft be?

Part 1  Descent rates implied by the last two frequency readings (00:19:29 and 00:19:37 UTC), for every
        possible horizontal speed and direction, along the arc.
Part 2  Unpiloted end of flight.  A point-mass glider (no thrust, elevator fixed at the cruise trim, so the
        lift coefficient stays at its trim value) whose bank angle drifts because nothing holds the wings
        level (spiral mode + a small roll bias).  Many random cases are flown from fuel exhaustion; those that
        reproduce the two measured descent rates two minutes later are kept, and their distance from the arc
        point to the impact is recorded.
Part 3  Piloted case: somebody recovers from that dive and glides as far as possible.
Output: results/endgame.json, figs/endgame.png
"""
import json
import math
from pathlib import Path

import numpy as np

import sat

HERE = Path(__file__).resolve().parent
G = 9.80665
MASS = 174_369.0 + 300.0      # zero-fuel weight + unusable fuel, kg
S = 427.8                     # wing area, m2
CD0, K = 0.021, 0.0458        # clean, engines windmilling; best glide ratio ~16
FT = 0.3048


def isa(h):
    """Density (kg/m3) and speed of sound (m/s) at height h (m), standard atmosphere."""
    h = np.clip(h, 0, 20000)
    T = np.where(h < 11000, 288.15 - 0.0065 * h, 216.65)
    p = np.where(h < 11000, 101325 * (T / 288.15) ** 5.2559, 22632 * np.exp(-(h - 11000) / 6341.6))
    return p / (287.05 * T), np.sqrt(1.4 * 287.05 * T)


def descent_ranges():
    out = {}
    for lat in (-30.0, -34.0, -36.0, -38.0):
        res = {}
        for label, tm, obs in (("00:19:29", "00:19:29.416", 182.0), ("00:19:37", "00:19:37.443", -2.0)):
            t = sat.hms(tm)
            lon = sat.arc_lon(sat.hms("00:19:29.416"), 18400.0, lat, 6.0)
            vals = []
            for gs in (150.0, 250.0, 350.0, 450.0, 520.0):
                for trk in range(0, 360, 15):
                    for bias in (146.0, 150.2, 154.0):
                        for err in (-5.0, 0.0, 5.0):
                            f0 = sat.bfo(t, lat, lon, 6.0, gs, trk, 0.0, bias=bias)
                            f1 = sat.bfo(t, lat, lon, 6.0, gs, trk, -1000.0, bias=bias)
                            vals.append((obs + err - f0) / (f1 - f0) * 1000.0)
            res[label] = [float(np.min(vals)), float(np.max(vals))]
        out[str(lat)] = res
    return out


def simulate(n=60000, seed=1, dt=0.25, t_max=900.0):
    """Unpiloted descent.  Returns per case: descent rate at the two message times, impact time and distance."""
    rng = np.random.default_rng(seed)
    h = rng.uniform(30000, 40000, n) * FT
    rho, a = isa(h)
    mach = rng.uniform(0.60, 0.84, n)              # the speed had been decaying on one engine before the second quit
    V = mach * a
    cl_trim = MASS * G / (0.5 * rho * V ** 2 * S)   # fixed elevator: lift coefficient stays at trim
    gam = np.zeros(n)
    psi = np.zeros(n)
    phi = np.radians(rng.normal(0, 2.0, n))
    tau = rng.uniform(15.0, 120.0, n)               # spiral-mode e-folding time, s
    p0 = np.radians(rng.normal(0, 0.4, n))          # roll-rate bias from asymmetry, rad/s
    t_msg = rng.uniform(90.0, 150.0, n)             # log-on request about 2 min after fuel exhaustion
    x = np.zeros(n); y = np.zeros(n)
    roc1 = np.full(n, np.nan); roc2 = np.full(n, np.nan)
    x1 = np.full(n, np.nan); y1 = np.full(n, np.nan); h1 = np.full(n, np.nan); v2 = np.full(n, np.nan); h2 = np.full(n, np.nan)
    t_imp = np.full(n, np.nan); d_imp = np.full(n, np.nan)
    alive = np.ones(n, bool)
    t = 0.0
    while t < t_max and alive.any():
        rho, a = isa(h)
        q = 0.5 * rho * V ** 2
        m = V / a
        cl = np.minimum(cl_trim, 1.3)
        cd = CD0 + K * cl ** 2 + np.where(m > 0.86, 12.0 * (m - 0.86) ** 2, 0.0)
        L, D = q * S * cl, q * S * cd
        dV = -D / MASS - G * np.sin(gam)
        dgam = (L * np.cos(phi) - MASS * G * np.cos(gam)) / (MASS * V)
        dpsi = L * np.sin(phi) / (MASS * V * np.maximum(np.cos(gam), 0.05))
        dphi = phi / tau + p0
        V = np.maximum(V + dV * dt, 40.0)
        gam = np.clip(gam + dgam * dt, -1.55, 1.2)
        psi = psi + dpsi * dt
        phi = np.clip(phi + dphi * dt, -math.pi, math.pi)
        x += V * np.cos(gam) * np.cos(psi) * dt * alive
        y += V * np.cos(gam) * np.sin(psi) * dt * alive
        h = h + V * np.sin(gam) * dt * alive
        t += dt
        rate = -V * np.sin(gam) / FT * 60.0
        k1 = alive & np.isnan(roc1) & (t >= t_msg)
        roc1[k1] = rate[k1]; x1[k1] = x[k1]; y1[k1] = y[k1]; h1[k1] = h[k1]
        k2 = alive & np.isnan(roc2) & (t >= t_msg + 8.0)
        roc2[k2] = rate[k2]; v2[k2] = V[k2]; h2[k2] = h[k2]
        hit = alive & (h <= 0)
        t_imp[hit] = t
        d_imp[hit] = np.hypot(x[hit] - np.where(np.isnan(x1[hit]), 0, x1[hit]), y[hit] - np.where(np.isnan(y1[hit]), 0, y1[hit])) / 1852.0
        alive &= ~hit
    return dict(roc1=roc1, roc2=roc2, t_imp=t_imp, d_imp=d_imp, t_msg=t_msg, h1=h1, h2=h2, v2=v2)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out = {"descent_ranges_fpm": descent_ranges()}
    for lat, r in out["descent_ranges_fpm"].items():
        print(f"lat {lat}: descent at 00:19:29 {r['00:19:29'][0]:,.0f} to {r['00:19:29'][1]:,.0f} ft/min; at 00:19:37 {r['00:19:37'][0]:,.0f} to {r['00:19:37'][1]:,.0f} ft/min")
    lo1 = min(r["00:19:29"][0] for r in out["descent_ranges_fpm"].values()); hi1 = max(r["00:19:29"][1] for r in out["descent_ranges_fpm"].values())
    lo2 = min(r["00:19:37"][0] for r in out["descent_ranges_fpm"].values()); hi2 = max(r["00:19:37"][1] for r in out["descent_ranges_fpm"].values())
    s = simulate()
    ok1 = (s["roc1"] >= lo1) & (s["roc1"] <= hi1)
    ok = ok1 & (s["roc2"] >= lo2) & (s["roc2"] <= hi2)
    d = s["d_imp"]
    def pct(a, p):
        a = a[np.isfinite(a)]
        return [float(np.percentile(a, x)) for x in p] if len(a) else None
    out["unpiloted"] = {
        "cases": int(len(d)), "match_first_reading": int(ok1.sum()), "match_both_readings": int(ok.sum()),
        "all_cases_nm_from_message_point_p50_p90_p99": pct(d, (50, 90, 99)),
        "matching_cases_nm_p50_p90_p99_max": pct(d[ok], (50, 90, 99, 100)),
        "matching_cases_seconds_to_impact_after_first_reading_p50_p90": pct((s["t_imp"] - s["t_msg"])[ok], (50, 90)),
        "matching_cases_height_ft_at_second_reading_p10_p50_p90": pct(s["h2"][ok] / FT, (10, 50, 90)),
    }
    u = out["unpiloted"]
    print(f"unpiloted: {u['cases']} cases, {u['match_first_reading']} match the first reading, {u['match_both_readings']} match both")
    print("  all cases: impact distance from the message point, nm (median, 90 %, 99 %):", [round(v, 1) for v in u["all_cases_nm_from_message_point_p50_p90_p99"]])
    if ok.sum():
        print("  matching cases: nm (median, 90 %, 99 %, max):", [round(v, 1) for v in u["matching_cases_nm_p50_p90_p99_max"]])
        print("  matching cases: seconds to impact (median, 90 %):", [round(v) for v in u["matching_cases_seconds_to_impact_after_first_reading_p50_p90"]])
        print("  matching cases: height at second reading, ft (10 %, 50 %, 90 %):", [round(v, -2) for v in u["matching_cases_height_ft_at_second_reading_p10_p50_p90"]])
    # the same test with the wider published ranges (Holland 2018), which allow for the frequency reference still
    # warming up after the power interruption: 2,900-14,800 then 13,800-25,300 ft/min
    okw = (s["roc1"] >= 2900) & (s["roc1"] <= 14800) & (s["roc2"] >= 13800) & (s["roc2"] <= 25300) & (s["roc2"] > s["roc1"])
    acc = (s["roc2"] - s["roc1"])[ok1] * FT / 60.0 / 8.0 / G
    out["unpiloted_wide_ranges"] = {
        "match_both_readings": int(okw.sum()),
        "nm_p50_p90_p99_max": pct(d[okw], (50, 90, 99, 100)),
        "seconds_to_impact_p50_p90_max": pct((s["t_imp"] - s["t_msg"])[okw], (50, 90, 100)),
        "downward_acceleration_g_between_readings_p50_p99_among_first_matches": pct(acc, (50, 99)),
        "needed_downward_acceleration_g": 0.67,
    }
    w = out["unpiloted_wide_ranges"]
    print(f"with the wider published ranges: {w['match_both_readings']} cases match; impact distance nm (median, 90 %, 99 %, max):",
          [round(v, 1) for v in w["nm_p50_p90_p99_max"]], "; seconds to impact (median, 90 %, max):", [round(v) for v in w["seconds_to_impact_p50_p90_max"]])
    print("downward acceleration between the readings in cases matching the first one, g (median, 99 %):", [round(v, 2) for v in w["downward_acceleration_g_between_readings_p50_p99_among_first_matches"]], "- the data need about 0.67 g")
    # piloted recovery: pull out of the dive at 2.0 g, then glide at the best ratio
    glide = {}
    ld = 1.0 / (2.0 * math.sqrt(CD0 * K))
    for h_ft in (15000, 25000, 35000):
        for vs in (15000.0,):
            v = 280.0                                  # true airspeed in the dive, m/s (about Mach 0.9)
            gam0 = math.asin(min(vs * FT / 60.0 / v, 0.99))
            r = v ** 2 / (G * (2.0 - 1.0))             # pull-out radius at 2 g
            dh = r * (1 - math.cos(gam0))              # height lost in the pull-out
            zoom = (v ** 2 - 130.0 ** 2) / (2 * G) * 0.85   # height regained slowing to best-glide speed, 15 % lost to drag
            h_glide = max(h_ft * FT - dh + zoom, 0.0)
            glide[str(h_ft)] = {"height_lost_in_pullout_ft": dh / FT, "zoom_gain_ft": zoom / FT, "glide_nm": h_glide * ld / 1852.0}
            print(f"piloted recovery from a {vs:,.0f} ft/min dive at {h_ft:,} ft: loses {dh / FT:,.0f} ft pulling out, regains {zoom / FT:,.0f} ft slowing down, then glides {h_glide * ld / 1852.0:.0f} nm (glide ratio {ld:.1f})")
    out["piloted_glide"] = glide
    out["glide_ratio"] = ld
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(d[np.isfinite(d)], bins=np.arange(0, 60, 1), color="#bbbbbb", label="all unpiloted cases")
    if okw.sum():
        ax.hist(d[okw], bins=np.arange(0, 60, 1), color="#c0392b", label="cases matching both descent readings (wide ranges)")
    ax.set_yscale("log"); ax.set_xlabel("impact distance from the position at 00:19:29 UTC (nautical miles)"); ax.set_ylabel("cases")
    ax.set_title("Unpiloted end of flight: distance from the 7th arc"); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(HERE / "figs" / "endgame.png", dpi=130)
    (HERE / "results" / "endgame.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
