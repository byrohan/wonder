#!/usr/bin/env python3
"""What the reef north of the Norwich City wreck looks like at the sea level of each key moment of July 1937.

For each moment the hindcast gives the sea level at Gardner; the lower of the two sea-level cases is used
(the Kanton trend run back to 1937, 0.128 m lower), which shows the reef with the least water. The clear
Sentinel-2 pass whose sea level at the moment of the pass is closest is then shown in near infrared, where
bare reef is bright and water is black. The box is the strip of sections 5 and 31. Writes out/moments.png"""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from reef import load, clear_scenes, rowcol, WRECK

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
MOMENTS = [("Low water, 2 July 1750 GMT", "1937-07-02 17:50"), ("Last message, 2 July 2013", "1937-07-02 20:13"), ("Earliest radio-passing arrival, 2 July 2200", "1937-07-02 22:00"), ("Arrival after the last message, 2 July 2330", "1937-07-02 23:30"),
           ("Mokapu 215 bearing, 5 July 0630", "1937-07-05 06:30"), ("'281 north' message, 5 July 1200", "1937-07-05 12:00"), ("Mokapu bearings (175, then 213), 4 July 1512", "1937-07-04 15:12"), ("Navy planes overhead, 9 July 1945", "1937-07-09 19:45")]

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok])))
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; d = json.load(open(os.path.join(O, "reef_1937.json")))["msl_1937_about_record_mean_m"]
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; fig, ax = plt.subplots(2, 4, figsize=(15, 11)); rows = []; r0, r1, c0, c1 = wr - 85, wr + 20, wc - 30, wc + 45; NL = chr(10)
    haze = np.array([np.median(blue[i, r0:r1, c0:wc - 5]) for i in range(len(when))])                        # blue over the sea just off the strip: cloud and haze raise it
    for a, (name, ts) in zip(ax.ravel(), MOMENTS):
        lv = float(np.interp((pd.Timestamp(ts) - t.index[0]).total_seconds(), (t.index - t.index[0]).total_seconds().values, t.values)); target = lv + d
        near = np.where(ok & (np.abs(h - target) <= 0.05))[0]; i = int(near[np.argmin(haze[near])]) if len(near) else int(np.argmin(np.where(ok, np.abs(h - target), 9)))
        a.imshow(np.clip(nir[i, r0:r1, c0:c1] / 2600, 0, 1), cmap="gray", interpolation="nearest"); a.plot(wc - c0, wr - r0, "+", color="red", ms=14, mew=1.8); a.add_patch(Rectangle((wc - c0, wr - 70 - r0), 15, 60, fill=False, ec="#f1c40f", lw=1.3))
        a.set_title(f"{name}{NL}sea {target:+.2f} m (lower 1937 case); no-change case {lv:+.2f} m{NL}pass of {str(when[i])[:10]}, sea {h[i]:+.2f} m", fontsize=8.3); a.set_xticks([]); a.set_yticks([])
        rows.append(dict(moment=name, sea_level_1937_lower_case_m=round(target, 2), sea_level_1937_no_change_m=round(lv, 2), pass_date=str(when[i])[:10], pass_sea_level_m=round(float(h[i]), 2)))
    fig.suptitle("The reef north of the Norwich City wreck (red cross) at the sea level of each moment of July 1937, from satellite passes at matching sea levels." + NL + "Near infrared: bare reef is bright, water is black, land is white. Yellow box: the 600 m strip. Each panel is 750 m wide.", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.subplots_adjust(hspace=0.24); fig.savefig(os.path.join(O, "moments.png"), dpi=90); json.dump(rows, open(os.path.join(O, "moments.json"), "w"), indent=1); [print(r) for r in rows]

if __name__ == "__main__":
    main()
