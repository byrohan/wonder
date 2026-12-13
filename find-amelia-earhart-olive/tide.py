#!/usr/bin/env python3
"""Tide hindcast for July 1937 from the Kanton (Canton Island) tide gauge, the nearest long record to
Gardner Island (Nikumaroro, about 200 nm to the south-west).

Hourly sea level 1972-2026 from the University of Hawaii Sea Level Center (station 013, GMT, mm), harmonic
analysis with utide, reconstruction for 1-10 July 1937. Checks the hindcast skill by fitting on the years
from 1990 and predicting the 1970s, a gap of the kind that matters here. Writes out/tide_kanton_1937.csv
(minute resolution is not needed; 10-minute steps) and out/tide_fit.json."""
import os, json
import numpy as np, pandas as pd, requests, utide

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
URL = "https://uhslc.soest.hawaii.edu/data/csv/fast/hourly/h013.csv"; LAT = -2.8

def load():
    p = os.path.join(D, "kanton.csv")
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True); r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content)
    d = pd.read_csv(p, header=None, names=["y", "m", "d", "h", "mm"]); t = pd.to_datetime(dict(year=d.y, month=d.m, day=d.d, hour=d.h))
    s = pd.Series(d.mm.values.astype(float), index=t); s[s < -30000] = np.nan; return s

def main():
    os.makedirs(O, exist_ok=True); s = load(); ok = s.dropna(); print("Kanton hourly values:", len(ok), "from", ok.index[0], "to", ok.index[-1])
    # skill test: fit on 1990 onward, predict the earliest decade of the record
    late = ok[ok.index >= "1990-01-01"]; early = ok[ok.index < "1982-01-01"]
    c1 = utide.solve(late.index, late.values, lat=LAT, method="ols", conf_int="none", trend=False, nodal=True, verbose=False)
    pe = utide.reconstruct(early.index, c1, verbose=False).h; res = early.values - early.values.mean() - (pe - pe.mean())
    # timing error of the predicted tide: lag that maximises the correlation, on a 6-minute grid
    lags = np.arange(-60, 61, 6); cc = []
    for L in lags:
        pr = utide.reconstruct(early.index + pd.Timedelta(minutes=int(L)), c1, verbose=False).h; cc.append(np.corrcoef(pr, early.values)[0, 1])
    skill = dict(fit_years="1990-2026", test_years="%d-1981" % early.index[0].year, n_test=int(len(early)), tide_sd_mm=round(float(np.std(pe)), 1), residual_sd_mm=round(float(np.std(res)), 1),
                 correlation=round(float(np.corrcoef(pe, early.values)[0, 1]), 4), best_lag_min=int(lags[int(np.argmax(cc))]))
    print("skill:", skill)
    c = utide.solve(ok.index, ok.values, lat=LAT, method="ols", conf_int="none", trend=False, nodal=True, verbose=False)
    big = sorted(zip(c.name, c.A, c.g), key=lambda x: -x[1])[:8]; print("largest constituents (mm, phase deg):", [(n, round(a, 1), round(g, 1)) for n, a, g in big])
    t37 = pd.date_range("1937-07-01 00:00", "1937-07-10 23:50", freq="10min"); h = utide.reconstruct(t37, c, verbose=False).h; h = h - c.mean
    pd.DataFrame(dict(gmt=t37.strftime("%Y-%m-%d %H:%M"), tide_mm=np.round(h, 1))).to_csv(os.path.join(O, "tide_kanton_1937.csv"), index=False)
    json.dump(dict(skill=skill, constituents=[dict(name=n, amp_mm=round(float(a), 2), phase_deg=round(float(g), 2)) for n, a, g in sorted(zip(c.name, c.A, c.g), key=lambda x: -x[1])[:20]],
                   range_1937_mm=[round(float(h.min()), 1), round(float(h.max()), 1)]), open(os.path.join(O, "tide_fit.json"), "w"), indent=1)
    hw = [(t37[i].strftime("%d %H:%M"), round(h[i])) for i in range(1, len(h) - 1) if h[i] > h[i - 1] and h[i] >= h[i + 1] or h[i] < h[i - 1] and h[i] <= h[i + 1]]
    print("high and low waters 2-4 July 1937 GMT:", [x for x in hw if x[0][:2] in ("02", "03", "04")])

if __name__ == "__main__":
    main()
