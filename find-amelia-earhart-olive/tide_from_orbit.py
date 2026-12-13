#!/usr/bin/env python3
"""Does the tide prediction keep time at Gardner itself? A check from the satellite images.

There has never been a tide gauge at Gardner, so the hindcast's timing there rests on the ocean model
(gardner_tide.py). But the reef is its own tide staff: each of the 116 clear Sentinel-2 passes shows it more or
less flooded. If the predicted tide ran early or late at Gardner, the reef's brightness would follow the
prediction less well. This refits the reef strip's flooding curve with the prediction shifted from -180 to
+180 minutes and reports which shift the images prefer. All passes are at 22:07 GMT, so the test works through
the tide's slow march against the clock (the pass meets every phase of the tide over two weeks).
Also compares the two versions of the hindcast (ocean, lagoon_gauge). Writes out/tide_from_orbit.json"""
import os, json
import numpy as np, pandas as pd
import reef, gardner_tide

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    when, tide, an, nir, red, blue = reef.load(); ok, sea = reef.clear_scenes(nir, red, blue); wr, wc = reef.rowcol(*reef.WRECK)
    rr, cc = np.mgrid[reef.R0:reef.R1, reef.C0:reef.C1]; strip = (((wr - rr) * 10 > 100) & ((wr - rr) * 10 <= 700) & ((cc - wc) * 10 > 0) & ((cc - wc) * 10 <= 150)).ravel()
    y = (nir[:, reef.R0:reef.R1, reef.C0:reef.C1] - sea[:, None, None]).reshape(len(when), -1)[ok][:, strip]; a = np.where(np.isfinite(an), an, np.nanmean(an[ok]))[ok]; t = pd.DatetimeIndex(when)[ok]
    out = dict(clear_passes=int(ok.sum()), strip_pixels=int(strip.sum()), versions={})
    for version in ("ocean", "lagoon_gauge"):
        f, _ = gardner_tide.predictor(version); rows = []
        for lag in range(-180, 181, 15):                      # positive lag: the real tide at Gardner runs later than predicted
            h = np.asarray(f(t - pd.Timedelta(minutes=lag))) / 1000.0 + a; zb, kb, ab, r2, n = reef.fit(y, h); good = (ab > 300) & (ab < 3500) & (zb > -0.79) & (zb < 0.59) & np.isfinite(r2)
            rows.append(dict(lag_min=lag, pixels=int(good.sum()), median_r2=round(float(np.median(r2[good])), 4), mean_r2=round(float(np.mean(r2[good])), 4), median_z_m=round(float(np.median(zb[good & (r2 > 0.5)])), 3)))
        m = np.array([r["mean_r2"] for r in rows]); lags = np.array([r["lag_min"] for r in rows]); i = int(np.argmax(m))
        if 0 < i < len(m) - 1:
            den = m[i - 1] - 2 * m[i] + m[i + 1]; best = float(lags[i] + 7.5 * (m[i - 1] - m[i + 1]) / den) if den != 0 else float(lags[i])
        else: best = float(lags[i])
        within = lags[m >= m.max() - 0.01]; out["versions"][version] = dict(best_lag_min=round(best), mean_r2_at_best=float(m.max()), mean_r2_at_zero=float(m[lags == 0][0]), lags_within_0p01_of_best=[int(within.min()), int(within.max())], scan=rows)
        print(version, "best lag", round(best), "min | r2 at best", m.max(), "at zero", m[lags == 0][0], "| lags within 0.01:", within.min(), within.max()); print("   ", [(r["lag_min"], r["mean_r2"], r["median_z_m"]) for r in rows[::2]])
    json.dump(out, open(os.path.join(O, "tide_from_orbit.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
