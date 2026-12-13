#!/usr/bin/env python3
"""Does cloud that slips through the clear-pass filter change the fit-free reef result of section 31?

Section 34 found that some passes counted as clear have a small cloud (or its shadow) over the reef. Here each
pass gets three extra tests round the strip: the open sea just off the reef edge is not brightened (cloud),
the scrub just inland is neither brightened in red (cloud) nor darkened in near infrared (shadow). The table
of section 31 (strip brightness by sea level, as a share of its low-tide value) is then recomputed on the
passes that survive. Writes out/cloud_guard.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
BINS = [(-0.8, -0.3), (-0.3, -0.1), (-0.1, 0.0), (0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.45), (0.45, 0.7)]

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok])))
    wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; n = len(when); strip = np.array([np.median(nir[i, wr - 70:wr - 10, wc:wc + 15].astype(float)) - sea[i] for i in range(n)])
    off = np.array([np.percentile(nir[i, wr - 75:wr - 5, wc - 40:wc - 22].astype(float), 90) - sea[i] for i in range(n)])          # open sea west of the reef edge
    lr = np.array([np.median(red[i, wr - 70:wr - 10, wc + 40:wc + 60]) for i in range(n)]); ln = np.array([np.median(nir[i, wr - 70:wr - 10, wc + 40:wc + 60]) for i in range(n)])   # scrub inland
    good = ok & (off < 250) & (lr < 1.4 * np.median(lr[ok])) & (ln > 0.8 * np.median(ln[ok])); out = dict(clear_passes=int(ok.sum()), passes_after_guard=int(good.sum()), table=[])
    for nm, m in (("all", ok), ("guarded", good)):
        base = float(np.median(strip[m & (h < -0.3)])); row = []
        for a, b in BINS:
            k = m & (h >= a) & (h < b); row.append(dict(sea=[a, b], passes=int(k.sum()), share=round(float(np.median(strip[k]) / base), 3) if k.sum() else None))
        hi = m & (h >= 0.3); out["table"].append(dict(passes=nm, low_tide_brightness=round(base), rows=row, high_passes=int(hi.sum()), high_passes_over_half=int((strip[hi] > 0.5 * base).sum()), high_passes_under_quarter=int((strip[hi] < 0.25 * base).sum())))
    for t in out["table"]:
        print(t["passes"], t["low_tide_brightness"], [(r["passes"], r["share"]) for r in t["rows"]], t["high_passes"], t["high_passes_over_half"], t["high_passes_under_quarter"])
    json.dump(out, open(os.path.join(O, "cloud_guard.json"), "w"), indent=1)

if __name__ == "__main__":
    main()


def guard_mask():
    """The cloud and shadow guard of main(), for other scripts."""
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); wr, wc = [int(round(v)) for v in rowcol(*WRECK)]; n = len(when)
    off = np.array([np.percentile(nir[i, wr - 75:wr - 5, wc - 40:wc - 22].astype(float), 90) - sea[i] for i in range(n)])
    lr = np.array([np.median(red[i, wr - 70:wr - 10, wc + 40:wc + 60]) for i in range(n)]); ln = np.array([np.median(nir[i, wr - 70:wr - 10, wc + 40:wc + 60]) for i in range(n)])
    return ok & (off < 250) & (lr < 1.4 * np.median(lr[ok])) & (ln > 0.8 * np.median(ln[ok]))
