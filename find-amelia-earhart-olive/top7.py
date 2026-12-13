#!/usr/bin/env python3
"""A plain map of the seven most likely 10 x 10 nm squares of the consensus order (section 80).

    python3 top7.py        # out/top7.png   (needs the outputs of where_final.py outline and plan_all.py)
"""
import json
import os

import numpy as np

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
N = 7


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    from scipy.ndimage import gaussian_filter
    z = np.load(os.path.join(O, "where_final_outline.npz"))
    after = z["after"].astype(float)
    after /= after.sum()
    cov, _ = where.chart_mask("outline", 0)
    xe, ye = where.X_EDGES, where.Y_EDGES
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    kx = 60 * np.cos(np.radians(where.HOWLAND[0]))
    xy = lambda lat, lon: ((lon - where.HOWLAND[1]) * kx, (lat - where.HOWLAND[0]) * 60)
    fig, ax = plt.subplots(figsize=(9, 10.5))
    ax.set_facecolor("#eef3f7")
    show = np.ma.masked_less(gaussian_filter(after, 1.0), after.max() * 0.03)
    ax.imshow(show, origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], cmap="YlOrRd", alpha=0.85, vmax=np.quantile(after, 0.9995), zorder=1)
    ax.contourf(xc, yc, gaussian_filter(cov.astype(float), 1.0), levels=[0.5, 2], colors=["#9aa3ab"], alpha=0.55, zorder=2)
    ax.text(-27, 22, "already searched\nby sonar\n(2002 to 2017)", color="#4a5258", fontsize=10, ha="center", va="center", style="italic", zorder=3)
    order = json.load(open(os.path.join(O, "plan_all.json")))["order"][:N]
    lines = []
    for r in order:
        e, n = xy(r["lat"], r["lon"])
        al, ac = where.to_line(e, n)
        k = (np.floor(al / 10), np.floor(ac / 10))
        cor = np.array([(k[0] + da) * 10 * where.U337 + (k[1] + dc) * 10 * where.U067 for da, dc in ((0, 0), (1, 0), (1, 1), (0, 1))])
        ax.add_patch(Polygon(cor, closed=True, fill=False, ec="#10243d", lw=2.2, zorder=5))
        ax.text(e, n, str(r["rank"]), color="#10243d", fontsize=17, fontweight="bold", ha="center", va="center", zorder=6)
        lines.append("%d    %.2f N   %.2f W    %2.0f nm from Howland" % (r["rank"], r["lat"], -r["lon"], r["nm_from_howland"]))
    ax.plot(0, 0, "o", color="k", ms=7, zorder=7)
    ax.annotate("Howland Island", (0, 0), xytext=(-8, 0), textcoords="offset points", fontsize=11, fontweight="bold", ha="right", va="center", zorder=7)
    ax.plot(*where.BAKER_XY, "o", color="k", ms=6, zorder=7)
    ax.annotate("Baker Island", where.BAKER_XY, xytext=(9, -3), textcoords="offset points", fontsize=10, fontweight="bold", zorder=7)
    ax.text(0.98, 0.985, "square: centre (lat, lon)\n" + "\n".join(lines), transform=ax.transAxes, fontsize=8.5, family="monospace", ha="right", va="top",
            bbox=dict(fc="white", ec="#888", alpha=0.92), zorder=8)
    ax.plot([-50, -40], [-66, -66], color="k", lw=3)
    ax.text(-45, -64.5, "10 nm", ha="center", fontsize=9)
    ax.annotate("N", (50, -55), xytext=(50, -67), fontsize=11, fontweight="bold", ha="center", arrowprops=dict(arrowstyle="-|>", color="k", lw=1.5))
    ax.set_xlim(-55, 55)
    ax.set_ylim(-70, 60)
    ax.set_xlabel("nautical miles east of Howland")
    ax.set_ylabel("nautical miles north of Howland")
    ax.set_title("The seven most likely squares (each 10 x 10 nm)\nshading: how likely each spot is, after the searches that found nothing", fontsize=11)
    ax.set_aspect("equal")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "top7.png"), dpi=120)


if __name__ == "__main__":
    main()
