#!/usr/bin/env python3
"""Day by day on the reef strip, 2 to 10 July 1937: when it was bare, when it was bare and dark, how deep the
water got, and how many of TIGHAR's credible receptions fall in each state.

The Gardner account needs three things of the reef: bare enough at night to run an engine and transmit
(2 to 7 July), and then enough water and surf to carry the aircraft off before the morning of 9 July.
Night is the Sun more than 6 degrees below the horizon at Gardner (simple solar formula, good to a few minutes).
Days are GMT days. Writes out/daybyday.json"""
import os, json
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); LAT, LON = -4.675, -174.518

def sun_elev(t):
    doy = t.day_of_year.values + (t.hour.values + t.minute.values / 60) / 24; g = 2 * np.pi / 365.25 * (doy - 1)
    dec = 0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g); eot = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g) - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    ha = np.radians((t.hour.values * 60 + t.minute.values + eot + 4 * LON) / 4 - 180); la = np.radians(LAT); return np.degrees(np.arcsin(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha)))

def main():
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]; dark = sun_elev(t.index) < -6
    sig = pd.read_csv(os.path.join(O, "signals_with_tide.csv"), parse_dates=["gmt"]); sig = sig[sig.credibility == "credible"]; out = {}
    for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r["msl_1937_about_record_mean_m"])):
        dep = (t + d - z).clip(lower=0); rows = []
        for day in range(2, 10):
            m = (dep.index.day == day); w = dep[m]; dk = dark[m]; s = sig[sig.gmt.dt.day == day]; hrs = (dep.index - dep.index[0]).total_seconds().values / 3600; sd = np.array([float(np.interp((x - dep.index[0]).total_seconds() / 3600, hrs, dep.values)) for x in s.gmt])
            rows.append(dict(day=f"{day} July", hours_bare=round(float((w == 0).sum() / 6), 1), hours_bare_and_dark=round(float(((w == 0) & dk).sum() / 6), 1), hours_dark=round(float(dk.sum() / 6), 1), deepest_m=round(float(w.max()), 2), deepest_at_gmt=w.idxmax().strftime("%H%M"),
                             hours_over_0p5m=round(float((w > 0.5).sum() / 6), 1), credible_receptions=int(len(s)), of_which_strip_bare=int((sd == 0).sum()), of_which_over_0p3m=int((sd > 0.3).sum())))
        out[name] = rows; print(name); [print("  ", x) for x in rows]
    json.dump(out, open(os.path.join(O, "daybyday.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
