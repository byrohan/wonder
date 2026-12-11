"""Draw the grid-separation exclusion and the August 2012 overlap."""

import argparse
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from dual_zodiac import lahiri
from horizons_check import jd_tt
from sky import JplSky, noon_jd


def plot(kernel, output):
    years = np.arange(675, 2051)
    offset = lahiri(np.array([noon_jd(int(y)) for y in years]))
    distance = np.abs((offset + 15) % 30 - 15)
    begin = datetime(2012, 8, 3, 13, 59)
    sec = np.arange(-10.0, 41.0, 0.25)
    jd = jd_tt(begin) + sec / 86400
    lon = JplSky(kernel).positions(jd)
    moon_boundary = (lon[:, 1] - 330) * 3600
    last_side = (126 - (lon[:, 1] - lon[:, 6])) * 3600
    teal, ink, amber = "#006c80", "#18394e", "#b3512b"
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.1), layout="constrained")
    for panel in (ax, bx):
        panel.spines[["top", "right"]].set_visible(False)
        panel.spines[["bottom", "left"]].set_color("#a8b7bd")
        panel.tick_params(colors=ink, labelsize=9)
        panel.grid(axis="y", color="#e6ecef", lw=0.8)
        panel.set_axisbelow(True)
    ax.fill_between(years, 6, distance, where=distance >= 6, color="#dceceb", interpolate=True)
    ax.plot(years, distance, color=teal, lw=2.3)
    ax.axhline(6, color=ink, ls="--", lw=1)
    ax.text(
        1360, 9.1, "Mixed in both\ngeometrically impossible", ha="center", color=ink, fontsize=9
    )
    ax.set(xlabel="Year (CE)", ylabel="Nearest tropical–Lahiri boundary spacing (°)", ylim=(4, 16))
    ax.set_title(
        "When the two grids can overlap", loc="left", fontsize=12, fontweight="bold", color=ink
    )
    start_overlap = np.interp(0, moon_boundary, sec)
    end_overlap = np.interp(0, last_side[::-1], sec[::-1])
    bx.axvspan(start_overlap, end_overlap, color="#dceceb")
    bx.axhline(0, color=ink, lw=1)
    bx.plot(sec, moon_boundary, color=teal, lw=2.2, label="Moon past 330°")
    bx.plot(sec, last_side, color=amber, lw=2.2, label="Remaining 6° tolerance on Moon–Saturn")
    bx.set(xlabel="Seconds after 13:59 TT, 3 August 2012", ylabel="Angular margin (arcseconds)")
    bx.set_title(
        "The 22-second overlap in 2012",
        loc="left",
        fontsize=12,
        fontweight="bold",
        color=ink,
    )
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), frameon=False, fontsize=8.4)
    fig.savefig(output, dpi=175, facecolor="white", bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("kernel", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    plot(a.kernel, a.output)
