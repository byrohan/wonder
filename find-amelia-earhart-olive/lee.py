"""Which side of Nikumaroro takes the surf, season by season?

The reef strip north of the Norwich City wreck faces west-north-west. The
ships of July 1937 logged the swell coming from the south-east (seastate.py),
which would put the strip in the island's lee. This script checks that against
the satellite record instead of assuming it.

Breaking water is white in near infrared and open sea is black. For every
clear Sentinel-2 pass (the whole-atoll stack of atoll_fetch.py) it takes the
band of open sea 10 to 50 m outside the reef edge, where there is no rock at
any tide, and counts the share of that band that is foam-bright. The band is
split by the way each stretch of reef faces, and the stretch beside the strip
is taken on its own. Passes are grouped by season.

Needs data/s2_atoll.npz (run atoll_fetch.py). Writes out/lee.json, out/lee.png
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyproj
from scipy import ndimage

import reef

HERE = os.path.dirname(os.path.abspath(__file__))
D, O = os.path.join(HERE, "data"), os.path.join(HERE, "out")
FOAM = 500          # near-infrared reflectance above the open sea, scaled as in the L2A product
SEASONS = {"Jun-Aug": (6, 7, 8), "Sep-Nov": (9, 10, 11), "Dec-Feb": (12, 1, 2), "Mar-May": (3, 4, 5)}


def main():
    z = np.load(os.path.join(D, "s2_atoll.npz"))
    when = pd.to_datetime(z["when"])
    nir = z["nir"].astype(np.float32)
    x0, y0 = [float(v) for v in z["origin"]]
    S, R, C = nir.shape
    sea = np.median(nir[:, 350:700, 5:60], axis=(1, 2))
    # clear sky judged from the island's own vegetation, as in atoll.py
    veg = np.median(nir[::6], axis=0) > 2800
    v = np.array([np.median(nir[s][veg]) for s in range(S)])
    ratio = v / np.median(v)
    clear = (ratio > 0.9) & (ratio < 1.12) & (sea < 600)

    dark = np.percentile(nir[clear] - sea[clear][:, None, None], 25, axis=0) < 150
    lab, _ = ndimage.label(dark)
    border = (set(lab[0, :]) | set(lab[-1, :]) | set(lab[:, 0]) | set(lab[:, -1])) - {0}
    open_sea = np.isin(lab, list(border))
    d_out = ndimage.distance_transform_edt(open_sea)
    band = open_sea & (d_out >= 1) & (d_out <= 5)

    # the way each stretch of reef faces: downhill on a smoothed map of the island
    gy, gx = np.gradient(ndimage.gaussian_filter((~open_sea).astype(float), 25))
    face = np.degrees(np.arctan2(-gx, gy)) % 360
    sector = (face // 30).astype(int)

    tr = pyproj.Transformer.from_crs(4326, 32701, always_xy=True)
    e, n = tr.transform(reef.WRECK[1], reef.WRECK[0])
    wc, wr = int((e - x0) / 10), int((y0 - n) / 10)
    strip = np.zeros_like(band)
    strip[wr - 70:wr - 10, max(wc - 60, 0):wc + 60] = True      # 100 to 700 m north of the wreck
    strip &= band

    A = nir[clear] - sea[clear][:, None, None]
    foam = A > FOAM
    month = when.month[clear]
    out = {"passes": int(S), "clear_passes": int(clear.sum()), "foam_threshold": FOAM,
           "band_pixels": int(band.sum()), "strip_band_pixels": int(strip.sum()),
           "strip_faces_deg": round(float(np.median(face[strip])), 0), "seasons": {}}
    for name, months in list(SEASONS.items()) + [("all year", tuple(range(1, 13)))]:
        sel = np.isin(month, months)
        fs = foam[sel][:, strip].mean(axis=1) * 100
        fa = foam[sel][:, band].mean(axis=1) * 100
        by = []
        for k in range(12):
            m = band & (sector == k)
            by.append(round(float(np.median(foam[sel][:, m].mean(axis=1)) * 100), 1))
        out["seasons"][name] = {
            "clear_passes": int(sel.sum()),
            "strip_foam_pct_median_p75_p90": [round(float(x), 1) for x in np.percentile(fs, [50, 75, 90])],
            "passes_with_no_foam_at_strip_pct": round(float((fs < 1).mean() * 100), 0),
            "passes_with_strip_foam_over_20pct": int((fs > 20).sum()),
            "whole_perimeter_foam_pct_median": round(float(np.median(fa)), 1),
            "foam_pct_median_by_facing_30deg_from_north": by,
        }
    with open(os.path.join(O, "lee.json"), "w") as f:
        json.dump(out, f, indent=1)

    fig = plt.figure(figsize=(9.5, 4.4))
    ang = np.radians(np.arange(15, 360, 30))
    for i, name in enumerate(("Jun-Aug", "Dec-Feb")):
        ax = fig.add_subplot(1, 2, i + 1, projection="polar")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        s = out["seasons"][name]
        ax.bar(ang, s["foam_pct_median_by_facing_30deg_from_north"], width=np.radians(28),
               color="#3b6ea5" if i == 0 else "#c46a3a", alpha=0.8)
        ax.plot([np.radians(out["strip_faces_deg"])] * 2, [0, 30], color="k", lw=1.5)
        ax.text(np.radians(out["strip_faces_deg"]), 33, "strip", ha="center", fontsize=8)
        ax.set_ylim(0, 35)
        ax.set_title("%s (%d clear passes)\nshare of the reef-edge band in foam, %%, by the way the reef faces"
                     % (name, s["clear_passes"]), fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(O, "lee.png"), dpi=130)

    print("clear passes", out["clear_passes"], " strip faces", out["strip_faces_deg"])
    for name, s in out["seasons"].items():
        print(" %-8s n %2d  strip foam median/p75/p90 %s  no foam in %d%% of passes  over 20%%: %d  "
              "whole perimeter %s  by facing %s" % (
                  name, s["clear_passes"], s["strip_foam_pct_median_p75_p90"],
                  s["passes_with_no_foam_at_strip_pct"], s["passes_with_strip_foam_over_20pct"],
                  s["whole_perimeter_foam_pct_median"], s["foam_pct_median_by_facing_30deg_from_north"]))


if __name__ == "__main__":
    main()
