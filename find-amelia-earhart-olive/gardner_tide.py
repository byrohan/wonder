#!/usr/bin/env python3
"""Carry the Kanton tide-gauge constants to Gardner Island (Nikumaroro) with NASA's GOT4.10c ocean tide
model, and hindcast the tide at Gardner for 1-10 July 1937.

For each of the model's constituents the gauge constant at Kanton is multiplied by the complex ratio
(model at Gardner) / (model at Kanton); other gauge constituents take the ratio of the main constituent
of their species (M2 or K1); long-period ones are left unchanged. Heights are relative to mean sea level:
no reef datum is assumed. Two versions are written: 'ocean' (the model's constants at Gardner, right for an ocean-side reef) and
'lagoon_gauge' (gauge constants carried across, which keeps the damping and delay of Kanton's lagoon).
Writes out/tide_gardner_1937.csv and out/gardner_transfer.json.
Needs tide.py to have downloaded the gauge data; downloads the model (32 MB) from NASA GSFC."""
import os, json, tarfile
import numpy as np, pandas as pd, requests, utide, netCDF4
from tide import load, LAT

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out"); G = os.path.join(D, "got")
URL = "https://earth.gsfc.nasa.gov/sites/default/files/2022-07/got4.10c.tar.gz"
KANTON = (-2.81, 360 - 171.72); GARDNER = (-4.675, 360 - 174.52)

def model(name, p):
    f = os.path.join(G, "GOT4.10c", "grids_oceantide_netcdf", name.lower() + ".nc")
    if not os.path.exists(f):
        os.makedirs(G, exist_ok=True); tgz = os.path.join(G, "got4.10c.tar.gz")
        if not os.path.exists(tgz):
            r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=600); r.raise_for_status(); open(tgz, "wb").write(r.content)
        with tarfile.open(tgz) as t: t.extractall(G, members=[m for m in t.getmembers() if "grids_oceantide_netcdf" in m.name and m.name.endswith(".nc") and ".." not in m.name])
    d = netCDF4.Dataset(f); la, lo = d["latitude"][:], d["longitude"][:]; a = np.ma.filled(d["amplitude"][:], np.nan); ph = np.ma.filled(d["phase"][:], np.nan)
    a[a > 1e30] = np.nan; z = a * 10.0 * np.exp(-1j * np.radians(ph))                # mm, complex with Greenwich phase lag
    i = np.searchsorted(la, p[0]) - 1; j = np.searchsorted(lo, p[1]) - 1; fy = (p[0] - la[i]) / (la[i + 1] - la[i]); fx = (p[1] - lo[j]) / (lo[j + 1] - lo[j])
    w = np.array([(1 - fy) * (1 - fx), (1 - fy) * fx, fy * (1 - fx), fy * fx]); v = np.array([z[i, j], z[i, j + 1], z[i + 1, j], z[i + 1, j + 1]]); ok = ~np.isnan(v)
    return complex(np.sum(w[ok] * v[ok]) / np.sum(w[ok]))                              # bilinear over the ocean cells present


def predictor(version="ocean"):
    """Return f(times) -> tide at Gardner in mm about the 1972-2026 mean sea level of the Kanton record, plus the Kanton
    record's own non-tidal residual (observed minus fitted tide), daily means, as a pandas Series."""
    s = load().dropna(); c = utide.solve(s.index, s.values, lat=LAT, method="ols", conf_int="none", trend=False, nodal=True, verbose=False)
    resid = pd.Series(s.values - utide.reconstruct(s.index, c, verbose=False).h, index=s.index).resample("1D").mean()
    names = ["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1"]; frq = c.aux.frq; A0, g0 = c.A.copy(), c.g.copy(); kM2, kK1 = list(c.name).index("M2"), list(c.name).index("K1")
    gauge = lambda k: A0[k] * np.exp(-1j * np.radians(g0[k])); zg = {n: model(n, GARDNER) for n in names}; zk = {n: model(n, KANTON) for n in names}
    for k, n in enumerate(c.name):
        semi, diur = 0.07 < frq[k] < 0.09, 0.03 < frq[k] < 0.05
        if version == "ocean": z = zg[n] if n in zg else gauge(k) * (zg["M2"] / gauge(kM2)) if semi else gauge(k) * (zg["K1"] / gauge(kK1)) if diur else gauge(k) if frq[k] < 0.03 else 0.0
        else: z = gauge(k) * ((zg[n] / zk[n]) if n in zg else (zg["M2"] / zk["M2"]) if semi else (zg["K1"] / zk["K1"]) if diur else 1.0)
        c.A[k] = abs(z); c.g[k] = np.degrees(-np.angle(z)) % 360 if abs(z) > 0 else 0.0
    mean = c.mean
    return (lambda times: utide.reconstruct(pd.DatetimeIndex(times), c, verbose=False).h - mean), resid

def main():
    os.makedirs(O, exist_ok=True); s = load().dropna()
    c = utide.solve(s.index, s.values, lat=LAT, method="ols", conf_int="none", trend=False, nodal=True, verbose=False)
    names = ["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1"]; ratio = {}; tab = []
    for n in names:
        zk, zg = model(n, KANTON), model(n, GARDNER); ratio[n] = zg / zk; k = list(c.name).index(n)
        tab.append(dict(name=n, gauge_kanton_mm=round(float(c.A[k]), 1), gauge_kanton_phase=round(float(c.g[k]), 1), model_kanton_mm=round(abs(zk), 1), model_kanton_phase=round(float(np.degrees(-np.angle(zk)) % 360), 1),
                        model_gardner_mm=round(abs(zg), 1), model_gardner_phase=round(float(np.degrees(-np.angle(zg)) % 360), 1), amp_ratio=round(abs(ratio[n]), 3), phase_lag_deg=round(float(np.degrees(-np.angle(ratio[n]))), 1)))
        print(tab[-1])
    frq = c.aux.frq; A0, g0 = c.A.copy(), c.g.copy(); t37 = pd.date_range("1937-07-01 00:00", "1937-07-10 23:50", freq="10min"); out = {}
    zg = {n: model(n, GARDNER) for n in names}; kM2, kK1 = list(c.name).index("M2"), list(c.name).index("K1")
    gauge = lambda k: A0[k] * np.exp(-1j * np.radians(g0[k]))
    for version in ("ocean", "lagoon_gauge"):
        # ocean: the model's own constants at Gardner (open-ocean reef); minor constituents scaled from the gauge by
        #        (model at Gardner) / (gauge at Kanton) of M2 or K1; shallow-water constituents of the lagoon dropped.
        # lagoon_gauge: gauge constants times (model at Gardner) / (model at Kanton): keeps Kanton lagoon's damping and delay.
        for k, n in enumerate(c.name):
            semi, diur = 0.07 < frq[k] < 0.09, 0.03 < frq[k] < 0.05
            if version == "ocean":
                z = zg[n] if n in zg else gauge(k) * (zg["M2"] / gauge(kM2)) if semi else gauge(k) * (zg["K1"] / gauge(kK1)) if diur else gauge(k) if frq[k] < 0.03 else 0.0
            else:
                z = gauge(k) * (ratio.get(n) or (ratio["M2"] if semi else ratio["K1"] if diur else 1.0))
            c.A[k] = abs(z); c.g[k] = np.degrees(-np.angle(z)) % 360 if abs(z) > 0 else 0.0
        out[version] = utide.reconstruct(t37, c, verbose=False).h - c.mean
    h = out["ocean"]
    pd.DataFrame(dict(gmt=t37.strftime("%Y-%m-%d %H:%M"), tide_ocean_mm=np.round(out["ocean"], 1), tide_lagoon_gauge_mm=np.round(out["lagoon_gauge"], 1))).to_csv(os.path.join(O, "tide_gardner_1937.csv"), index=False)
    hw = [(t37[i].strftime("%d %H:%M"), int(round(h[i]))) for i in range(1, len(h) - 1) if (h[i] > h[i - 1] and h[i] >= h[i + 1]) or (h[i] < h[i - 1] and h[i] <= h[i + 1])]
    lagoon = gauge(kM2) / model("M2", KANTON); print("Kanton gauge against the open-ocean model at Kanton, M2: amplitude ratio %.2f, delay %.0f min" % (abs(lagoon), np.degrees(-np.angle(lagoon)) / 360 * 12.4206 * 60))
    m2 = ratio["M2"]; lag_min = float(np.degrees(-np.angle(m2)) / 360 * 12.4206 * 60)
    json.dump(dict(transfer=tab, kanton_gauge_vs_ocean_model_m2=dict(amp_ratio=round(abs(lagoon), 3), delay_min=round(float(np.degrees(-np.angle(lagoon)) / 360 * 12.4206 * 60), 1)), m2_time_lag_gardner_after_kanton_min=round(lag_min, 1), high_and_low_waters_gmt=hw, range_mm=[round(float(h.min())), round(float(h.max()))]), open(os.path.join(O, "gardner_transfer.json"), "w"), indent=1)
    print("M2 at Gardner lags Kanton by %.0f min; amplitude ratio %.2f" % (lag_min, abs(m2))); print("Gardner high and low waters 2-5 July GMT:", [x for x in hw if x[0][:2] in ("02", "03", "04", "05")])

if __name__ == "__main__":
    main()
