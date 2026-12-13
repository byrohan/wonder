#!/usr/bin/env python3
"""Compare TIGHAR's 2006 tide table for Gardner (Brandenburg, 'Post-Loss Signal Statistics with Tide
Information', a public PDF on tighar.org; tide in inches above the Hull Island datum, computed with the
UK Hydrographic Office EasyTide model for Hull Island as a proxy) with the independent hindcast of
gardner_tide.py.

Fits  tighar_inches = a + b * hindcast_inches(t - lag)  over all tide values in the table and reports the
lag, the amplitude ratio b and the datum offset a (mean sea level in the table's datum). Then restates
the hindcast in the table's datum at the times that matter. Writes out/tighar_compare.json and .png"""
import os, re, json
import numpy as np, pandas as pd, requests
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from gardner_tide import model, GARDNER

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data", "tighar"); O = os.path.join(H, "out")
URL = "https://tighar.org/Projects/Earhart/Archives/Research/ResearchPapers/Brandenburg/TidalStudy/PLSigStatsandTide.pdf"
HULL = (-4.50, 360 - 172.17)

def table():
    p = os.path.join(D, "PLSigStatsandTide.pdf")
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True); r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=60); r.raise_for_status(); open(p, "wb").write(r.content)
    import pymupdf
    lines = [l.strip() for pg in pymupdf.open(p) for l in pg.get_text().split("\n")]; pts = []
    for i in range(1, len(lines) - 1):
        m = re.fullmatch(r"(\d{4})(?:-(\d{3,4}))?", lines[i]); t = re.fullmatch(r"(\d+)(?: to (\d+))?", lines[i - 1])
        if not (m and t and re.fullmatch(r"\d", lines[i + 1])): continue
        day = int(lines[i + 1]); t1 = m.group(1); t2 = m.group(2); t2 = t2 + "0" if t2 and len(t2) == 3 else t2
        if int(t1[:2]) > 23 or (t2 and int(t2[:2]) > 23): continue
        a = float(t.group(1)); b = float(t.group(2)) if t.group(2) else None; g = lambda s: pd.Timestamp(1937, 7, day, int(s[:2]), int(s[2:]))
        if b is None: pts.append((g(t1) if not t2 else g(t1) + (g(t2) - g(t1)) / 2, a))
        elif t2: pts += [(g(t1), a), (g(t2), b)]
    return pd.DataFrame(sorted(set(pts)), columns=["gmt", "tighar_in"])

def main():
    tb = table(); tide = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]); T0 = tide.gmt.iloc[0]; tt = (tide.gmt - T0).dt.total_seconds().values / 3600
    x = (tb.gmt - T0).dt.total_seconds().values / 3600; y = tb.tighar_in.values; out = dict(n_table_values=int(len(tb)), table_range_in=[float(y.min()), float(y.max())])
    for col in ("tide_ocean_mm", "tide_lagoon_gauge_mm"):
        best = None
        for lag in range(-120, 241, 5):
            h = np.interp(x - lag / 60, tt, tide[col].values) / 25.4; b, a = np.polyfit(h, y, 1); rms = float(np.sqrt(np.mean((a + b * h - y) ** 2)))
            if best is None or rms < best["rms_in"]: best = dict(lag_min=lag, amp_ratio=round(float(b), 3), msl_in_table_datum_in=round(float(a), 1), rms_in=round(rms, 2))
        h0 = np.interp(x, tt, tide[col].values) / 25.4; b0, a0 = np.polyfit(h0, y, 1); best["rms_in_at_zero_lag"] = round(float(np.sqrt(np.mean((a0 + b0 * h0 - y) ** 2))), 2); out[col] = best; print(col, best)
    # the same fit without the rows for 2 July, then day by day with that fit's scale and offset held
    hh = lambda xx, lag: np.interp(xx - lag / 60, tt, tide.tide_ocean_mm.values) / 25.4; d2 = (tb.gmt < "1937-07-03").values; best = None
    for lag in range(-120, 241, 5):
        b, a_ = np.polyfit(hh(x[~d2], lag), y[~d2], 1); rms = float(np.sqrt(np.mean((a_ + b * hh(x[~d2], lag) - y[~d2]) ** 2)))
        if best is None or rms < best[0]: best = (rms, lag, b, a_)
    rms, lag, b, a_ = best; res2 = y[d2] - (a_ + b * hh(x[d2], lag))
    out["without_2_july"] = dict(n=int((~d2).sum()), lag_min=lag, amp_ratio=round(float(b), 3), msl_in_table_datum_in=round(float(a_), 1), rms_in=round(rms, 2),
                                 rows_2_july=[dict(gmt=str(g)[:16], tighar_in=float(v), fit_in=round(float(v - r), 1), table_minus_fit_in=round(float(r), 1)) for g, v, r in zip(tb.gmt[d2], y[d2], res2)])
    print("without 2 July:", {k: v for k, v in out["without_2_july"].items() if k != "rows_2_july"}); print("   2 July rows:", out["without_2_july"]["rows_2_july"])
    out["by_day"] = {}
    for day, g in tb.groupby(tb.gmt.dt.day):
        xd = (g.gmt - T0).dt.total_seconds().values / 3600; yd = g.tighar_in.values; r = [(float(np.sqrt(np.mean((a_ + b * hh(xd, L) - yd) ** 2))), L) for L in range(-240, 241, 5)]; rr, L = min(r)
        out["by_day"][str(day)] = dict(n=int(len(g)), best_lag_min=L, rms_in=round(rr, 2), rms_in_at_common_lag=round(float(np.sqrt(np.mean((a_ + b * hh(xd, lag) - yd) ** 2))), 2))
    print("by day:", out["by_day"])
    a = out["tide_ocean_mm"]["msl_in_table_datum_in"]; inch = lambda ts: round(float(a + np.interp((pd.Timestamp(ts) - T0).total_seconds() / 3600, tt, tide.tide_ocean_mm.values) / 25.4), 1)
    near = lambda ts: [float(v) for g, v in zip(tb.gmt, tb.tighar_in) if abs((g - pd.Timestamp(ts)).total_seconds()) <= 1800]
    key = ["1937-07-02 17:50", "1937-07-02 20:13", "1937-07-02 21:00", "1937-07-02 21:30", "1937-07-02 22:30", "1937-07-02 23:15", "1937-07-03 00:00", "1937-07-03 02:00", "1937-07-03 06:00", "1937-07-03 07:00", "1937-07-04 15:00", "1937-07-05 14:17", "1937-07-07 17:17"]
    out["hindcast_in_table_datum"] = {k: dict(hindcast_in=inch(k), tighar_table_in=near(k)) for k in key}
    for k, v in out["hindcast_in_table_datum"].items(): print(k, v)
    full = a + tide.tide_ocean_mm.values / 25.4; sel = (tide.gmt >= "1937-07-02 12:00") & (tide.gmt <= "1937-07-10 00:00")
    out["hindcast_max_in_table_datum_2_to_9_july"] = round(float(full[sel.values].max()), 1); out["tighar_aircraft_spot_in"] = 52; out["tighar_max_tide_for_engine_in"] = 76
    zg, zh = model("M2", GARDNER), model("M2", HULL); r = zh / zg; out["model_m2_hull_vs_gardner"] = dict(amp_ratio=round(abs(r), 3), hull_later_min=round(float(np.degrees(-np.angle(r)) / 360 * 12.4206 * 60), 1)); print("Hull vs Gardner, M2, model:", out["model_m2_hull_vs_gardner"], "max", out["hindcast_max_in_table_datum_2_to_9_july"])
    tb.assign(gmt=tb.gmt.dt.strftime("%Y-%m-%d %H:%M")).to_csv(os.path.join(O, "tighar_tide_table.csv"), index=False); json.dump(out, open(os.path.join(O, "tighar_compare.json"), "w"), indent=1)
    fig, ax = plt.subplots(figsize=(13, 4)); ax.plot(tide.gmt[sel], full[sel.values], "k-", lw=1, label="this hindcast, ocean tide at Gardner (shifted to the table's datum)")
    ax.plot(tb.gmt, tb.tighar_in, "o", color="tab:red", ms=4, label="TIGHAR 2006 table (EasyTide, Hull Island proxy)"); ax.axhline(52, color="0.5", ls="--", lw=0.8); ax.text(pd.Timestamp("1937-07-02 13:00"), 53, "TIGHAR's assumed reef height at the aircraft (52 in)", fontsize=7)
    ax.set_ylabel("inches above Hull Island datum"); ax.set_xlabel("GMT, July 1937"); ax.legend(fontsize=8, loc="lower right"); plt.tight_layout(); plt.savefig(os.path.join(O, "tighar_compare.png"), dpi=120)

if __name__ == "__main__":
    main()
