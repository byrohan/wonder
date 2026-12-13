#!/usr/bin/env python3
"""How wide is the bare beach beside the reef strip north of the Norwich City wreck?

If the reef was under water, the only dry ground for an aircraft was the beach. Bare sand is bright in red
light as well as in near infrared; scrub is bright in near infrared but dark in red; water is dark in both.
Beach here: median red above 2000 and median near infrared above 2500 in the clear passes with the sea 0.30 m
or more above its mean, so it is sand that stays dry at high water. Width is counted along east-west rows of
10 m pixels, 100 to 700 m north of the wreck. A Lockheed 10E spans 16.8 m. Writes out/beach.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok])))
    hi = ok & (h >= 0.30); N = np.median(nir[hi], axis=0); R = np.median(red[hi], axis=0); out = dict(passes_high=int(hi.sum()), electra_wingspan_m=16.8)
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; rows = np.arange(wr - 70, wr - 10)
    for thr in (1800, 2000, 2300):
        sand = (R > thr) & (N > 2500); width = np.array([int(sand[r, wc - 5:wc + 60].sum()) * 10 for r in rows]); has = width > 0; best = cur = 0
        for x in has:
            cur = cur + 1 if x else 0; best = max(best, cur)
        out[f"red_above_{thr}"] = dict(width_m_p10_p50_p90=[int(x) for x in np.percentile(width, [10, 50, 90])], widest_m=int(width.max()), rows_with_none=int((~has).sum()), rows_30m_or_wider=int((width >= 30).sum()), of_rows=int(len(rows)), longest_unbroken_run_m=int(best * 10))
        if thr == 2000:
            out["widths_m_north_to_south"] = [int(x) for x in width]
    print(out); json.dump(out, open(os.path.join(O, "beach.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
