#!/usr/bin/env python3
"""Do the post-loss radio signals that TIGHAR rates credible fall at low water on Gardner's reef?

Inputs: out/catalog.csv (catalog.py) and out/tide_gardner_1937.csv (gardner_tide.py).
Statistic: mean tide height (mm about mean sea level) at the times of the credible receptions, and the
share of them below mean sea level. Two null models:
  labels - shuffle the credibility labels among all reported receptions (same listening times);
  shift  - slide the whole tide curve by a random lag of 0-24.84 h (keeps the bursts of signals intact).
Sensitivity: both tide versions, tide timing moved by -90..+90 min, night-time receptions only, and
bursts collapsed to one event per hour and listening site. Writes out/signals_tide.json and .png"""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); rng = np.random.default_rng(1937)
tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); T0 = tide.gmt.iloc[0]; tt = (tide.gmt - T0).dt.total_seconds().values / 3600.0
cat = pd.read_csv(os.path.join(O, "catalog.csv"), parse_dates=["gmt"]); rec = cat[cat.credibility != "tx"].copy(); rec["h"] = (rec.gmt - T0).dt.total_seconds() / 3600.0
rec["gardner_local_h"] = (rec.gmt.dt.hour + rec.gmt.dt.minute / 60 - 11) % 24; rec["night"] = (rec.gardner_local_h >= 18.5) | (rec.gardner_local_h < 6.0)

def height(hours, col, lag_h=0.0): return np.interp(np.asarray(hours) - lag_h, tt, tide[col].values, period=None)
def test(d, col, lag_h=0.0, n=20000):
    hh = height(d.h.values, col, lag_h); cred = (d.credibility == "credible").values; obs = hh[cred].mean(); k = int(cred.sum())
    lab = np.array([hh[rng.permutation(len(hh))[:k]].mean() for _ in range(n)])
    lags = rng.uniform(0, 24.84, n); sh = np.array([np.interp((d.h.values[cred] - lag_h + L - 24.0) % 180.0 + 24.0, tt, tide[col].values).mean() for L in lags[:4000]])
    return dict(n_receptions=int(len(d)), n_credible=k, mean_tide_credible_mm=round(float(obs), 1), mean_tide_other_mm=round(float(hh[~cred].mean()), 1) if (~cred).any() else None,
                share_credible_below_msl=round(float((hh[cred] < 0).mean()), 3), share_other_below_msl=round(float((hh[~cred] < 0).mean()), 3) if (~cred).any() else None,
                p_labels_lower=round(float((lab <= obs).mean()), 4), p_shift_lower=round(float((sh <= obs).mean()), 4), null_shift_mean_mm=round(float(sh.mean()), 1))

out = {}
for col in ("tide_ocean_mm", "tide_lagoon_gauge_mm"):
    out[col] = dict(all=test(rec, col), night_only=test(rec[rec.night], col))
    ev = rec.assign(hour=rec.gmt.dt.floor("h")).drop_duplicates(["hour", "where", "credibility"]); out[col]["one_per_hour_and_site"] = test(ev, col)
    out[col]["timing_sensitivity"] = {str(m): {k: v for k, v in test(rec, col, lag_h=m / 60.0, n=4000).items() if k in ("mean_tide_credible_mm", "share_credible_below_msl", "p_labels_lower", "p_shift_lower")} for m in (-90, -60, -30, 30, 60, 90)}
    print(col, json.dumps({k: v for k, v in out[col].items() if k != "timing_sensitivity"})); print("   timing:", json.dumps(out[col]["timing_sensitivity"]))
rec["tide_ocean_mm"] = np.round(height(rec.h.values, "tide_ocean_mm")); c = rec[rec.credibility == "credible"]
out["credible_by_day"] = {str(k): dict(n=int(len(g)), mean_tide_mm=round(float(g.tide_ocean_mm.mean())), below_msl=int((g.tide_ocean_mm < 0).sum())) for k, g in c.groupby(c.gmt.dt.day)}
out["credible_above_plus_200mm"] = [dict(id=r.id, gmt=str(r.gmt)[:16], where=r["where"], tide_mm=int(r.tide_ocean_mm)) for _, r in c[c.tide_ocean_mm > 200].iterrows()]
print("credible by day:", out["credible_by_day"]); print("credible receptions above +200 mm:", len(out["credible_above_plus_200mm"]), [(x["id"], x["tide_mm"]) for x in out["credible_above_plus_200mm"]][:30])
rec[["id", "gmt", "freq_khz", "where", "credibility", "night", "tide_ocean_mm"]].to_csv(os.path.join(O, "signals_with_tide.csv"), index=False)
json.dump(out, open(os.path.join(O, "signals_tide.json"), "w"), indent=1)
fig, ax = plt.subplots(figsize=(13, 4.2)); sel = (tide.gmt >= "1937-07-02 12:00") & (tide.gmt <= "1937-07-10 00:00"); ax.plot(tide.gmt[sel], tide.tide_ocean_mm[sel] / 1000, "k-", lw=1)
for d in range(2, 10):
    ax.axvspan(pd.Timestamp(1937, 7, d, 5, 30), pd.Timestamp(1937, 7, d, 17, 0), color="0.9", lw=0)
for cls, col, y in (("credible", "tab:green", 0), ("uncertain", "0.4", 0), ("not", "tab:red", 0)):
    g = rec[rec.credibility == cls]; ax.plot(g.gmt, g.tide_ocean_mm / 1000, "o", color=col, ms=5, alpha=0.75, label=f"{cls} ({len(g)})")
ax.axhline(0, color="0.5", lw=0.5); ax.set_ylabel("tide at Gardner, m about mean sea level"); ax.set_xlabel("GMT, July 1937 (grey: night at Gardner)"); ax.legend(fontsize=8, ncol=3, loc="upper left")
ax.set_title("Reported post-loss radio receptions (TIGHAR catalog and its credibility ratings) on the reconstructed ocean tide at Gardner Island", fontsize=9); plt.tight_layout(); plt.savefig(os.path.join(O, "signals_tide.png"), dpi=120)
