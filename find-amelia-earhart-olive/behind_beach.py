#!/usr/bin/env python3
"""What stands behind the beach beside the strip today: open scrub or closed canopy?

Shadow length in shadow.py depends on vegetation height, which is not measured. A proxy: the greenness index
NDVI = (NIR - red) / (NIR + red) from the median of the clear passes. Sparse low scrub on sand reads about 0.2
to 0.4, closed tree canopy 0.6 and more. For each row beside the strip: NDVI in the first 30 m behind the
sand, and how far inland the first pixel of 0.6 or more lies. Writes out/behind_beach.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK
from cloud_guard import guard_mask

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok]))); good = guard_mask(); hi = ok & (h >= 0.30)
    N = np.median(nir[good], axis=0).astype(float); Rd = np.median(red[good], axis=0).astype(float); ndvi = (N - Rd) / (N + Rd + 1); beach = (np.median(red[hi], axis=0) > 2000) & (np.median(nir[hi], axis=0) > 2500)
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; first30 = []; dist = []
    for r in range(wr - 70, wr - 10):
        b = np.where(beach[r, wc - 5:wc + 60])[0]
        if not len(b): continue
        c = wc - 5 + b[-1] + 1; line = ndvi[r, c:c + 60]; first30 += list(line[:3]); k = np.where(line >= 0.6)[0]; dist.append(int(k[0]) * 10 if len(k) else 600)
    out = dict(rows=len(dist), ndvi_first_30m_behind_sand_p10_p50_p90=[round(float(x), 2) for x in np.percentile(first30, [10, 50, 90])], metres_inland_to_first_ndvi_0p6_p10_p50_p90=[int(x) for x in np.percentile(dist, [10, 50, 90])], rows_with_canopy_within_30m=int((np.array(dist) <= 30).sum()))
    print(out); json.dump(out, open(os.path.join(O, "behind_beach.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
