#!/usr/bin/env python3
"""Do the credible receptions follow the searchers' own transmissions?

TIGHAR's catalog lists 62 transmissions made by the searchers (Itasca, Navy and Coast Guard stations, the
Honolulu broadcast station KGMB) beside the 120 receptions. Many "credible" receptions are read as replies to
those calls. A reply and a mistaken hearing of the searchers' own traffic both put a reception shortly after a
transmission, so the coupling does not say which; but its size is a fact about the catalog worth having.
For each reception: minutes since the latest catalogued transmission. Compared with the same receptions moved
by whole days (which keeps the hour of the night, when everyone was calling and listening).
Writes out/calls_and_answers.json"""
import os, json
import numpy as np, pandas as pd

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    c = pd.read_csv(os.path.join(O, "catalog.csv"), parse_dates=["gmt"]); tx = np.sort(c[c.credibility == "tx"].gmt.values.astype("datetime64[m]").astype(float)); out = dict(transmissions=int(len(tx)), by_rating={}, daily={})
    def since(t):
        i = np.searchsorted(tx, t, side="right") - 1; return np.where(i >= 0, t - tx[np.clip(i, 0, None)], np.nan)
    for cls in ("credible", "uncertain", "not"):
        t = c[c.credibility == cls].gmt.values.astype("datetime64[m]").astype(float); s = since(t); e = dict(n=int(len(t)))
        for win in (15, 30, 60):
            obs = float(np.nanmean(s <= win)) if len(t) else None; null = [float(np.mean(np.nan_to_num(since(t + k * 1440), nan=1e9) <= win)) for k in (-2, -1, 1, 2)]
            e[f"share_within_{win}_min_after_a_transmission"] = round(float(np.mean(np.nan_to_num(s, nan=1e9) <= win)), 3); e[f"same_moved_by_whole_days_{win}"] = [round(x, 3) for x in null]
        e["median_minutes_since_transmission"] = round(float(np.nanmedian(s)), 0); out["by_rating"][cls] = e; print(cls, e)
    d = pd.crosstab(c.gmt.dt.day, c.credibility); out["daily"] = {str(k): {kk: int(vv) for kk, vv in v.items()} for k, v in d.to_dict("index").items()}; print(d)
    r = np.corrcoef(d["tx"].values, d["credible"].values)[0, 1]; r2 = np.corrcoef(d["tx"].values, (d["not"] + d["uncertain"]).values)[0, 1]; out["daily_correlation_transmissions_vs_credible"] = round(float(r), 2); out["daily_correlation_transmissions_vs_other_receptions"] = round(float(r2), 2); print("daily correlation tx~credible", r, "tx~others", r2)
    json.dump(out, open(os.path.join(O, "calls_and_answers.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
