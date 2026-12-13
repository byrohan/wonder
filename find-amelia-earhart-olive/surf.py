#!/usr/bin/env python3
"""How far in from the reef edge does breaking surf usually reach beside the Norwich City wreck?

The Gardner story has the aircraft washed off the reef by surf within a week. Breaking water is white: bright
in near infrared, where still water is black. A first version of this script scored each pass on its own and
its "roughest" passes turned out, when drawn, to be small clouds over the reef, which the clear-pass filter
lets through. So this version uses only statistics across passes that a few clouded passes cannot move: for
each pixel, the median and the upper quartile of brightness over the clear passes with the sea 0.30 m or more
above its mean (reef flooded, so brightness on it is foam and not rock). Each east-west row beside the strip
(100 to 700 m north of the wreck) is scanned from the reef edge toward the beach, stopping 30 m short of the
sand. The reef edge in a row is the first pixel from the sea that is bright at low water.
Writes out/surf.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok])))
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; rows = np.arange(wr - 70, wr - 10); lo = ok & (h < -0.30); hi = ok & (h >= 0.30)
    L = np.median(nir[lo].astype(float) - sea[lo][:, None, None], axis=0); A = nir[hi].astype(float) - sea[hi][:, None, None]; beach = (np.median(red[hi], axis=0) > 2000) & (np.median(nir[hi], axis=0) > 2500)
    edge = {}; shore = {}
    for r in rows:
        b = np.where(beach[r, wc - 5:wc + 60])[0]; shore[r] = wc - 5 + (b[0] if len(b) else 60); e = np.where(L[r, max(wc - 25, 0):shore[r]] > 300)[0]; edge[r] = max(wc - 25, 0) + (e[0] if len(e) else 25)
    out = dict(passes_high=int(hi.sum()), strip_starts_m_in_from_reef_edge=int(np.median([wc - edge[r] for r in rows]) * 10), strip_ends_m_in_from_reef_edge=int(np.median([wc + 15 - edge[r] for r in rows]) * 10), reef_width_edge_to_beach_m=int(np.median([shore[r] - edge[r] for r in rows]) * 10))
    for name, q in (("in_half_the_passes_or_more", 50), ("in_a_quarter_of_the_passes_or_more", 75)):
        M = np.percentile(A, q, axis=0); out[name] = {}
        for thr in (500, 700, 1000):
            width = []; inner = []
            for r in rows:
                s = np.where(M[r, max(edge[r] - 5, 0):shore[r] - 3] > thr)[0]; off = edge[r] - max(edge[r] - 5, 0)
                width.append(len(s) * 10); inner.append((s[-1] - off + 1) * 10 if len(s) else 0)
            out[name][f"brighter_than_{thr}"] = dict(surf_band_width_m_p50_p90=[round(float(x)) for x in np.percentile(width, [50, 90])], inner_limit_m_in_from_reef_edge_p50_p90=[round(float(x)) for x in np.percentile(inner, [50, 90])], share_of_strip=round(float((M[wr - 70:wr - 10, wc:wc + 15] > thr).mean()), 3))
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "surf.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
