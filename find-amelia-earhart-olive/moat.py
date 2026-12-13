#!/usr/bin/env python3
"""Is the reef between the strip and the beach lower than the strip?

Median near-infrared brightness (sea-corrected) by distance seaward of the dry-sand beach of beach.py, beside
the strip 100 to 700 m north of the Norwich City wreck, in three sea-level bands, on the passes that survive
the cloud guard of cloud_guard.py. Writes out/moat.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK
from cloud_guard import guard_mask

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok]))); good = guard_mask()
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; rows = np.arange(wr - 70, wr - 10); hi = ok & (h >= 0.30)
    beach = (np.median(red[hi], axis=0) > 2000) & (np.median(nir[hi], axis=0) > 2500); out = {}
    for nm, (a, b) in (("lowest", (-0.8, -0.45)), ("low", (-0.45, -0.3)), ("near mean", (-0.1, 0.1))):
        m = good & (h >= a) & (h < b); A = np.median(nir[m].astype(float) - sea[m][:, None, None], axis=0); prof = {}
        for d0, d1 in ((1, 3), (3, 5), (5, 8), (8, 12), (12, 18)):
            v = []
            for r in rows:
                bcol = np.where(beach[r, wc - 5:wc + 60])[0]
                if len(bcol):
                    c = wc - 5 + bcol[0]; v += list(A[r, c - d1:c - d0])
            prof[f"{d0 * 10}-{d1 * 10} m seaward of the beach"] = round(float(np.median(v)))
        out[f"{nm} ({a} to {b} m), {int(m.sum())} passes"] = prof; print(nm, int(m.sum()), prof)
    json.dump(out, open(os.path.join(O, "moat.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
