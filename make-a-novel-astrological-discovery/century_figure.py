"""Plot deterministic century censuses and the spread across rolling historical windows."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np


def plot(history, windows, output):
    data = history["century_results"]
    starts = np.array([b["start"] for b in data])
    rows = [next(r for r in b["rows"] if r["orb"] == 6) for b in data]
    color = "#006c80"
    dark = "#173b51"
    grey = "#9caeb8"
    fig, (ax, right) = plt.subplots(
        1, 2, figsize=(11.0, 4.8), width_ratios=[1.8, 1], layout="constrained"
    )
    for panel in (ax, right):
        panel.spines[["top", "right", "left"]].set_visible(False)
        panel.spines["bottom"].set_color(grey)
        panel.tick_params(length=0, labelsize=9, pad=5, colors=dark)
    x = np.arange(len(starts))
    low, high, actual = (
        [100 * r[k] for r in rows] for k in ["origin_q05", "origin_q95", "mixed_fraction"]
    )
    ax.grid(axis="y", color="#e7ecef", linewidth=0.8, zorder=0)
    ax.vlines(x, low, high, lw=3.4, color=grey, zorder=2)
    ax.scatter(x, actual, s=30, color=color, zorder=3)
    ax.axhline(100 * 6 / 45, color="#b55430", linestyle="--", lw=1.5, zorder=2)
    ticks = list(range(0, len(x), 3))
    if len(x) - 1 not in ticks and (len(x) - 1 - ticks[-1]) > 1:
        ticks.append(len(x) - 1)
    ax.set_xticks(ticks, [str(starts[i]) for i in ticks])
    ax.set_xlabel("First year of each 100-year period (CE)", color=dark, labelpad=7)
    ax.set_ylabel("Mixed-element share of qualifying triple-times", color=dark, labelpad=7)
    ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    ax.set_title(
        "Grand trines at a 6° tolerance",
        loc="left",
        fontweight="bold",
        fontsize=13,
        color=dark,
        pad=12,
    )
    ax.legend(
        handles=[
            Line2D([], [], color=color, marker="o", ls="", label="Tropical origin"),
            Line2D([], [], color=grey, lw=3.5, label="5th–95th percentiles across origins"),
            Line2D([], [], color="#b55430", ls="--", label="Independent-longitude baseline"),
        ],
        loc="lower left",
        bbox_to_anchor=(0, -0.41),
        frameon=False,
        fontsize=8,
        ncol=1,
    )
    ws = windows["windows"]
    for i, r in enumerate(ws):
        lo, mid, hi = 100 * np.asarray(r["q05_median_q95_gap"])
        right.plot([lo, hi], [i, i], color=dark, lw=2.1, solid_capstyle="round")
        right.plot(mid, i, "o", color=color, ms=5)
    right.axvspan(-2, 2, color="#dcefeb", zorder=0)
    right.axvline(0, color=grey, lw=1, zorder=1)
    right.set_yticks(range(len(ws)), [f"{r['years']} years" for r in ws])
    right.invert_yaxis()
    right.set_xlabel(
        "Tropical share minus rotation mean\n(percentage points)", color=dark, labelpad=7
    )
    right.set_title(
        "Effect of window length", loc="left", fontweight="bold", fontsize=13, color=dark, pad=12
    )
    right.legend(
        handles=[
            Line2D([], [], color=dark, marker="o", label="5th, 50th and 95th percentiles"),
            Patch(color="#dcefeb", label="Within 2 percentage points"),
        ],
        loc="lower left",
        bbox_to_anchor=(0, -0.41),
        frameon=False,
        fontsize=8,
    )
    fig.savefig(output, dpi=180, facecolor="white", bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history", type=Path)
    p.add_argument("windows", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    plot(json.loads(a.history.read_text()), json.loads(a.windows.read_text()), a.output)
