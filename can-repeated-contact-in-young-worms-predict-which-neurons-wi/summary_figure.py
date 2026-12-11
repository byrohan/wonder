"""Plot the size and stability of the observed one-site improvement."""
import os

from fetch import ROOT
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "cache/matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main():
    out = ROOT / "results"
    area = pd.read_csv(out / "area-comparisons.csv")
    cross = pd.read_csv(out / "cross-adult-evaluation.csv")
    draws = pd.read_csv(out / "area-refit.csv")
    base_draws = pd.read_csv(out / "refit-draws.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.7), gridspec_kw={"width_ratios": [1.28, 1]})
    fig.subplots_adjust(left=.18, right=.97, bottom=.21, top=.77, wspace=.42)
    fig.text(.055, .91, "How much does larval contact improve the adult prediction?",
             fontsize=16, weight="bold", color="#162b36")
    fig.text(.055, .84, "Early synapse evidence  ·  ≥1 recorded site per adult  ·  7,889 eligible directions",
             fontsize=10.1, color="#53646b")
    ax = axes[0]
    conditions = [
        ("Count over baseline", "base", "any", "count"),
        ("Area over baseline", "base", "mean_area", "area_over_base"),
        ("Area over count", "any", "mean_area", "area_over_count"),
        ("Count after area", "mean_area", "mean_plus_any", "count_after_area"),
    ]
    for i, (label, first, second, col) in enumerate(conditions):
        j = len(conditions)-i-1
        row = area.query("target=='D7_and_D8' and baseline=='early' and threshold==1 and first==@first and second==@second").iloc[0]
        ds = (base_draws.query("replicate>=0 and baseline=='early' and threshold==1").delta_AP
              if col == "count" else draws.query("replicate>=0 and target=='D7_and_D8' and threshold==1")[col])
        lo, hi = ds.quantile([.025, .975])
        ax.plot([lo, hi], [j-.10]*2, lw=2.5, color="#bd642f", solid_capstyle="round")
        ax.plot([row.lo95, row.hi95], [j+.10]*2, lw=2.5, color="#38828c", solid_capstyle="round")
        ax.plot(row.delta_AP, j, "o", ms=5.5, color="#192c37", zorder=3)
    ax.axvline(0, color="#89959b", ls="--", lw=.9, zorder=0)
    ax.set_yticks(range(4), labels=[r[0] for r in reversed(conditions)])
    ax.set(ylim=(-.5, 3.5), xlim=(-.03,.101), xticks=[-.02,0,.02,.04,.06,.08,.10],
           xlabel="Change in average precision")
    ax.set_title("Two-adult consensus", loc="left", fontsize=12, weight="bold")
    ax.legend(handles=[Line2D([], [], color="#38828c", lw=2.5, label="Fixed scores"),
                       Line2D([], [], color="#bd642f", lw=2.5, label="Refitted models")],
              loc="upper left", bbox_to_anchor=(-.02,-.24), frameon=False, ncol=2, fontsize=8.5)
    ax = axes[1]
    color = ["#506370", "#39828b", "#ad5732"]
    labels = ["Baseline", "+ count", "+ area"]
    for i, adult in enumerate(["D7", "D8", "N2U"]):
        d = cross.query("threshold==1 and horizon=='early' and annotation=='Cook_N2U' and heldout==@adult")
        base = d.query("first=='base' and second=='any'").iloc[0]
        ar = d.query("first=='base' and second=='mean_area'").iloc[0]
        vals = [base.first_AP, base.second_AP, ar.second_AP]
        y = 2-i
        ax.plot([vals[0],vals[-1]], [y,y], color="#bac6c9", lw=2.2, zorder=1)
        for value, c in zip(vals, color):
            ax.scatter(value,y, color=c, s=39, edgecolor="white", linewidth=.5, zorder=2)
    ax.set(yticks=[0,1,2], yticklabels=["N2U","D8","D7"], ylim=(-.48,2.48), xlabel="Average precision")
    ax.set_title("One adult held out", loc="left", fontsize=12, weight="bold")
    ax.legend(handles=[Line2D([], [], marker="o", color=c, linestyle="None", label=label) for c, label in zip(color,labels)],
              loc="upper left", bbox_to_anchor=(-.055,-.24), frameon=False, ncol=3, fontsize=8.4,
              handletextpad=.2, columnspacing=.75)
    for ax in axes:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#72828a")
        ax.tick_params(axis="y", length=0, labelsize=9)
        ax.tick_params(axis="x", labelsize=8.5)
        ax.grid(axis="x", alpha=.15)
        ax.set_axisbelow(True)
    fig.savefig(out / "area-and-count.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
