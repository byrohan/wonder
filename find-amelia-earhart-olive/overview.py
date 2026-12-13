#!/usr/bin/env python3
"""One picture of where the sea map stands (sections 75 to 81).

    python3 overview.py        # out/overview.png

Needs the outputs of where_final.py outline, frame.py, plan_all.py, flank.py and ships.py.
"""
import json
import os

import numpy as np

import frame
import plan_all
import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    z = np.load(os.path.join(O, "where_final_outline.npz"))
    after, fs = z["after"].astype(float), z["found_share"].astype(float)
    after /= after.sum()
    cov, fit = where.chart_mask("outline", 0)
    xe, ye = where.X_EDGES, where.Y_EDGES
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    kx = 60 * np.cos(np.radians(where.HOWLAND[0]))
    xy = lambda lat, lon: ((lon - where.HOWLAND[1]) * kx, (lat - where.HOWLAND[0]) * 60)
    C, squares, _ = frame.yellow_frame()
    Q = frame.to_nm(C, fit)
    drift = plan_all.model_maps()["drift west-south-west 14 kt"] * unnoticed() * (1 - fs)
    from scipy.ndimage import gaussian_filter
    drift = gaussian_filter(drift, 2.0)                              # four runs: smooth the sampling noise before drawing
    drift /= drift.sum()
    o = np.sort(drift.ravel())[::-1]
    lev = o[np.searchsorted(np.cumsum(o), 0.5)]                      # the contour holding half of the drift map
    fig, ax = plt.subplots(figsize=(10.5, 12.5))
    ax.imshow(after, origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], cmap="inferno", vmax=np.quantile(after, 0.9995))
    ax.contour(xc, yc, cov, levels=[0.5], colors="cyan", linewidths=0.8)
    ax.contour(xc, yc, drift, levels=[lev], colors="magenta", linewidths=1.2, linestyles="--")
    ax.plot(*np.r_[Q, Q[:1]].T, color="yellow", lw=1.3)
    for r in json.load(open(os.path.join(O, "plan_all.json")))["order"][:20]:
        e, n = xy(r["lat"], r["lon"])
        al, ac = where.to_line(e, n)
        k = (np.floor(al / 10), np.floor(ac / 10))
        cor = [(k[0] + da) * 10 * where.U337 + (k[1] + dc) * 10 * where.U067 for da, dc in ((0, 0), (1, 0), (1, 1), (0, 1), (0, 0))]
        ax.plot(*np.array(cor).T, color="w", lw=1.0)
        ax.text(e, n, str(r["rank"]), color="w", fontsize=7, ha="center", va="center")
    for v in json.load(open(os.path.join(O, "ships.json")))["vessels"]:
        e, n = xy(v["lat"], v["lon"])
        ax.plot(e, n, "^", mfc="none", mec="lime", ms=9, mew=1.5)
        ax.annotate(v["when"][:10], (e, n), xytext=(-8, 6) if e < -40 else (6, 5), ha="right" if e < -40 else "left", textcoords="offset points", color="lime", fontsize=7)
    ax.plot(-87, 0, "o", mfc="none", mec="lime", ms=10)
    ax.annotate("2023 sonar target\n(rock, 2024)", (-87, 0), xytext=(-10, -22), textcoords="offset points", color="lime", fontsize=7, ha="center")
    e, n = xy(0.2411, -176.6678)
    ax.plot(e, n, "*", color="w", ms=9)
    ax.annotate("2009 contact", (e, n), xytext=(6, -10), textcoords="offset points", color="w", fontsize=7)
    ax.plot(0, 0, "c+", ms=12, mew=2)
    ax.annotate("Howland", (0, 0), xytext=(5, 5), textcoords="offset points", color="c", fontsize=8)
    ax.plot(*where.BAKER_XY, "cx", ms=9, mew=2)
    ax.annotate("Baker", where.BAKER_XY, xytext=(5, -10), textcoords="offset points", color="c", fontsize=8)
    ax.set_xlim(-125, 80)
    ax.set_ylim(-95, 135)
    ax.set_xlabel("nm east of Howland")
    ax.set_ylabel("nm north of Howland")
    ax.set_title("Where the sea map stands.  Colour: what remains after the sonar of 2002-2017 (section 75).\n"
                 "Cyan: charted sonar.  Yellow: the frame on the searchers' chart (78).  White boxes: the consensus search order, first 2,000 sq nm (80).\n"
                 "Magenta dashes: where half of what remains would lie if the wind was not allowed for (81).  Green: vessels seen from orbit (73).", fontsize=8.5)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "overview.png"), dpi=110)


if __name__ == "__main__":
    main()
