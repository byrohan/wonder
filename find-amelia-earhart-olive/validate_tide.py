#!/usr/bin/env python3
"""How well does the GOT4.10c ocean tide model time the tide at central Pacific tide gauges?

For seven University of Hawaii Sea Level Center gauges, fit the hourly record (last six years) with utide
and compare the gauge's M2 and S2 constants with the model's at the same place. The M2 phase difference,
in minutes, is the timing error to expect when the model is used at Gardner Island, where there is no gauge.
Also predicts each gauge's whole tide from the model alone (eight constituents) and reports the timing
lag that best matches the gauge. Writes out/validate_tide.json"""
import os, json
import numpy as np, pandas as pd, requests, utide
from gardner_tide import model

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
ST = {2: ("Tarawa", 1.36, 172.93), 4: ("Nauru", -0.53, 166.91), 11: ("Christmas", 2.01, 202.51), 13: ("Kanton", -2.81, 188.29), 24: ("Penrhyn", -8.98, 201.95), 25: ("Funafuti", -8.50, 179.21), 56: ("Pago Pago", -14.28, 189.32)}
NAMES = ["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1"]

def hourly(i):
    p = os.path.join(D, "h%03d.csv" % i) if i != 13 else os.path.join(D, "kanton.csv")
    if not os.path.exists(p):
        r = requests.get("https://uhslc.soest.hawaii.edu/data/csv/fast/hourly/h%03d.csv" % i, headers={"User-Agent": "research-script/1.0"}, timeout=180); r.raise_for_status(); open(p, "wb").write(r.content)
    d = pd.read_csv(p, header=None, names=["y", "m", "d", "h", "mm"]); s = pd.Series(d.mm.values.astype(float), index=pd.to_datetime(dict(year=d.y, month=d.m, day=d.d, hour=d.h))); s[s < -30000] = np.nan
    return s.dropna()

def main():
    rows = []
    for i, (name, la, lo) in ST.items():
        s = hourly(i); s = s[s.index >= s.index[-1] - pd.Timedelta(days=6 * 365)]
        c = utide.solve(s.index, s.values, lat=la, method="ols", conf_int="none", trend=False, nodal=True, verbose=False)
        r = dict(gauge=name, lat=la, lon=lo, n_hours=int(len(s)))
        for n, per in (("M2", 12.4206), ("S2", 12.0)):
            k = list(c.name).index(n); z = model(n, (la, lo)); dph = ((c.g[k] - np.degrees(-np.angle(z)) + 180) % 360) - 180
            r[n] = dict(gauge_mm=round(float(c.A[k]), 1), model_mm=round(abs(z), 1), amp_ratio_gauge_over_model=round(float(c.A[k] / abs(z)), 3), gauge_later_than_model_min=round(float(dph / 360 * per * 60), 1))
        # whole-tide check: predict with the model's eight constituents only and find the best-matching lag
        for k, n in enumerate(c.name):
            if n in NAMES: z = model(n, (la, lo)); c.A[k] = abs(z); c.g[k] = np.degrees(-np.angle(z)) % 360
            else: c.A[k] = 0.0
        last = s[s.index >= s.index[-1] - pd.Timedelta(days=365)]; best = (None, -2)
        for L in range(-90, 91, 5):
            pr = utide.reconstruct(last.index - pd.Timedelta(minutes=L), c, verbose=False).h; cc = np.corrcoef(pr, last.values)[0, 1]
            if cc > best[1]: best = (L, cc)
        r["whole_tide_best_lag_min"] = best[0]; r["whole_tide_correlation_at_best_lag"] = round(float(best[1]), 4); rows.append(r)
        print(name, r["M2"], "whole-tide lag", best[0], "min, r", round(best[1], 3))
    open_coast = [r["M2"]["gauge_later_than_model_min"] for r in rows if r["gauge"] != "Kanton"]
    summ = dict(m2_timing_other_six_gauges_min=dict(mean=round(float(np.mean(open_coast)), 1), sd=round(float(np.std(open_coast)), 1), min=min(open_coast), max=max(open_coast)))
    print(summ); json.dump(dict(gauges=rows, summary=summ), open(os.path.join(O, "validate_tide.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
