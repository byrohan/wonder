#!/usr/bin/env python3
"""One picture of the week: the tide over the reef strip at Gardner, 2-9 July 1937, with the last message, the
credible receptions (filled if they pass both physical tests of core_set.py), the six radio bearings, the
'281' message and the Navy overflight. Writes out/week.png"""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; t = t["1937-07-02 12:00":"1937-07-09 23:59"]; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]
    c = pd.read_csv(os.path.join(O, "core_set.csv"), parse_dates=["gmt"]); cr = c[c.credibility == "credible"]; lev = lambda x: np.interp(x.astype("int64"), t.index.values.astype("int64"), t.values)
    fig, ax = plt.subplots(figsize=(13, 4.6)); ax.plot(t.index, t.values, color="#3b6ea5", lw=1.2, label="sea level at Gardner (hindcast)"); ax.fill_between(t.index, z, np.maximum(t.values, z), color="#3b6ea5", alpha=0.18, label="water over the reef strip")
    box = dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5); xr = pd.Timestamp("1937-07-07 06:00")
    ax.axhline(z, color="#8a6d3b", lw=1.2); ax.text(xr, z - 0.105, "reef strip north of the wreck, measured from orbit (+0.02 m)", fontsize=8, color="#6e5426", bbox=box); ax.axhline(0.65, color="0.45", lw=0.9, ls="--"); ax.text(t.index[5], 0.88, "dashed: height TIGHAR's 2006 table assumes for the aircraft (+0.65 m)", fontsize=8, color="0.3", bbox=box)
    core = cr[cr.core]; rest = cr[~cr.core]; ax.scatter(rest.gmt, lev(rest.gmt.values), s=26, facecolors="none", edgecolors="#b03a2e", lw=1, label="credible reception, fails a physical test", zorder=3); ax.scatter(core.gmt, lev(core.gmt.values), s=26, color="#1e8449", label="credible reception, passes both", zorder=3)
    for i, name, off in (("41512PY", "Mokapu '175'", (-46, 6)), ("41523PU", "Mokapu 213", (44, 10)), ("50630PU", "Mokapu 215", (-48, 4)), ("51105HD", "Howland SSE/NNW", (-62, 8)), ("51223WD", "Wake 144", (44, -4))):
        g = c[c.id == i].gmt.iloc[0]; y = float(lev(np.array([g.to_datetime64()]))[0]); ax.annotate(name, (g, y), xytext=off, textcoords="offset points", ha="center", fontsize=7.5, bbox=box, arrowprops=dict(arrowstyle="-", lw=0.6))
    g = pd.Timestamp("1937-07-05 11:30"); ax.annotate("'281 north'", (g, float(lev(np.array([g.to_datetime64()]))[0])), xytext=(52, -16), textcoords="offset points", ha="center", fontsize=7.5, bbox=box, arrowprops=dict(arrowstyle="-", lw=0.6))
    ax.axvline(pd.Timestamp("1937-07-02 20:13"), color="k", lw=0.8); ax.text(pd.Timestamp("1937-07-02 20:50"), -1.02, "last message, 2013 GMT", fontsize=7.5, bbox=box); ax.axvspan(pd.Timestamp("1937-07-09 19:13"), pd.Timestamp("1937-07-09 20:48"), color="#d4ac0d", alpha=0.35); ax.text(pd.Timestamp("1937-07-09 20:00"), -1.02, "Navy planes overhead", fontsize=7.5, ha="right", bbox=box)
    import matplotlib.dates as mdates
    ax.xaxis.set_major_locator(mdates.DayLocator()); ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d July")); ax.set_ylabel("metres about mean sea level"); ax.set_xlabel("GMT (tick at 0000)"); ax.set_ylim(-1.1, 1.0)
    ax.legend(fontsize=7.5, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False); ax.set_title("Gardner Island reef, 2-9 July 1937: when could an aircraft on the reef have been transmitting?", fontsize=10); fig.tight_layout(); fig.savefig(os.path.join(O, "week.png"), dpi=140)

if __name__ == "__main__":
    main()
