#!/usr/bin/env python3
"""Mean sea level at the Phoenix Islands in July 1937: what the state of El Nino adds.

Every water depth in this folder carries two sea-level cases: no change since the gauge era, and the Kanton
gauge's trend run back to 1937 (0.13 m lower). There is a third thing that moves sea level here by as much: El
Nino. This script measures it. Monthly mean sea level at Kanton (1972-2026) is fitted with a trend, the
seasons and the Nino 3.4 index (HadISST, NOAA PSL, back to 1870), then read off at July 1937, for which the
index is known. The residual scatter is the month-to-month uncertainty that no model removes.
Writes out/sealevel_1937.json"""
import os, json, requests
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
URL = "https://psl.noaa.gov/data/timeseries/month/data/nino34.long.anom.data"

def nino():
    p = os.path.join(D, "enso", "nino34.long.anom.data")
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True); r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "w").write(r.text)
    rows = {}
    for line in open(p):
        f = line.split()
        if len(f) == 13 and f[0].isdigit():
            for m in range(12):
                v = float(f[m + 1])
                if v > -90: rows[(int(f[0]), m + 1)] = v
    return rows

def main():
    k = pd.read_csv(os.path.join(D, "kanton.csv"), header=None, names=["y", "m", "d", "h", "mm"]); k = k[k.mm > -30000]; g = k.groupby(["y", "m"]).mm.agg(["mean", "count"]).reset_index(); g = g[g["count"] >= 500]
    n = nino(); g["t"] = g.y + (g.m - 0.5) / 12
    def design(df, lag):
        def idx(y, m):
            mm = m - lag; yy = y
            while mm < 1: mm += 12; yy -= 1
            return n.get((yy, mm), np.nan)
        x = np.array([idx(int(y), int(m)) for y, m in zip(df.y, df.m)]); S = np.zeros((len(df), 11))
        for j in range(11): S[:, j] = (df.m.values == j + 2)
        return np.column_stack([np.ones(len(df)), df.t.values - 2000, x, S]), x
    best = None
    for lag in range(0, 7):
        X, x = design(g, lag); ok = ~np.isnan(x); b, *_ = np.linalg.lstsq(X[ok], g["mean"].values[ok], rcond=None); res = g["mean"].values[ok] - X[ok] @ b; r = dict(lag=lag, mm_per_degC=round(float(b[2]), 1), trend_mm_per_yr=round(float(b[1]), 2), residual_sd_mm=round(float(res.std()), 1), b=b, mean_all=float(g["mean"].values[ok].mean()))
        print({kk: v for kk, v in r.items() if kk != "b"})
        if best is None or r["residual_sd_mm"] < best["residual_sd_mm"]: best = r
    lag = best["lag"]; b = best["b"]; X0, _ = design(g, lag); b0, *_ = np.linalg.lstsq(X0[:, [0, 1] + list(range(3, 14))], g["mean"].values, rcond=None); res0 = g["mean"].values - X0[:, [0, 1] + list(range(3, 14))] @ b0
    q = pd.DataFrame(dict(y=[1937], m=[7])); q["t"] = q.y + (q.m - 0.5) / 12; Xq, xq = design(q, lag); enso_mm = float(b[2] * xq[0])
    months = {f"{y}-{m:02d}": n[(y, m)] for y, m in ((1937, 3), (1937, 4), (1937, 5), (1937, 6), (1937, 7), (1937, 8))}
    big = g.assign(x=design(g, lag)[1]); el = big[big.x >= 1.5]; la = big[big.x <= -1.0]; Xall, _ = design(g, lag); fit_noenso = Xall[:, [0, 1] + list(range(3, 14))] @ np.r_[b[:2], b[3:]]
    out = dict(gauge_months=int(len(g)), best_lag_months=lag, sea_level_mm_per_degC_of_nino34=best["mm_per_degC"], trend_mm_per_yr=best["trend_mm_per_yr"], residual_sd_mm_with_enso=best["residual_sd_mm"], residual_sd_mm_without_enso=round(float(res0.std()), 1),
               nino34_1937=months, nino34_used_for_july_1937=round(float(xq[0]), 2), enso_contribution_july_1937_mm=round(enso_mm, 1),
               in_strong_el_nino_months_sea_level_stood_mm_above_trend=round(float((el["mean"].values - fit_noenso[(big.x >= 1.5).values]).mean()), 0), strong_el_nino_months=int(len(el)), in_la_nina_months_mm=round(float((la["mean"].values - fit_noenso[(big.x <= -1.0).values]).mean()), 0),
               share_of_all_months_since_1870_with_index_within_half_a_degree=round(float(np.mean([abs(v) <= 0.5 for v in n.values()])), 2))
    print(out); json.dump(out, open(os.path.join(O, "sealevel_1937.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
