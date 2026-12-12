"""Figures for the README. Run after scan.py, curtin.py, kaam.py.

    python figures.py     # writes figs/arc_scan.png, figs/kaam.png, figs/map.png
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from geographiclib.geodesic import Geodesic
from obspy import UTCDateTime

import kaam
import look
import scan
import seis

FIG = seis.HERE / "figs"
G = Geodesic.WGS84


def arc_scan():
    lats, lons = seis.arc_points(*scan.ARC_LAT)
    summ = json.loads((scan.RES / "scan_summary.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={"width_ratios": [2.2, 1, 1]})
    mat = np.load(scan.RES / "mat_near3.npy")
    lo = scan.T_LAST - 600
    im = ax[0].imshow(mat, aspect="auto", origin="lower", cmap="magma", vmin=0, vmax=14,
                      extent=[-10, (mat.shape[1] - 600) / 60, lats[0], lats[-1]])
    ax[0].axvline(0, color="w", lw=0.8)
    ax[0].axvline(2.5, color="c", lw=0.8, ls="--")
    ax[0].axvline(20, color="c", lw=0.8, ls=":")
    ax[0].set_xlabel("assumed impact time, minutes after 00:19:37 UTC")
    ax[0].set_ylabel("latitude on 7th arc")
    ax[0].set_title("Stack over Amsterdam I., Cocos, Christmas I. (2-8 Hz)")
    fig.colorbar(im, ax=ax[0], label="summed z (max 18)")
    best = np.load(scan.RES / "best_near3.npy")
    for a, (tier, (t0, t1)), lab in zip(ax[1:], scan.TIERS.items(), ("impact within 150 s", "impact within 20 min")):
        r, ctrl = scan.rank_window(best, t0, t1)
        a.hist(ctrl, bins=40, color="0.6")
        a.axvline(r["observed"], color="r", lw=2, label=f"8 March: {r['observed']:.1f} (p={r['p_empirical']:.2f})")
        a.axvline(r["control_p99"], color="k", ls="--", lw=1, label="top 1 % of controls")
        a.set_title(f"{lab}: {r['n_control']} control windows", fontsize=10)
        a.set_xlabel("largest stack in window")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "arc_scan.png", dpi=110)
    plt.close(fig)


def kaam_fig():
    res = json.loads((scan.RES / "kaam.json").read_text())
    fig, ax = plt.subplots(4, 1, figsize=(13, 9))
    # (a) positive control, vertical, 1-4 Hz
    t0 = UTCDateTime("2014-03-07T07:40:39")
    tr = look.trace("GE.KAAM..BHZ", t0, 720, 1, 4)
    ax[0].plot(tr.times(), tr.data, lw=0.4, color="k")
    for lab, t in (("P", 97), ("S", 166), ("T", 461)):
        ax[0].axvline(t, color="r", lw=0.8)
        ax[0].text(t + 3, ax[0].get_ylim()[1] * 0.75, lab, color="r")
    ax[0].set_title("Positive control: Mw 5.1 Carlsberg Ridge earthquake, 2014-03-07 07:40:39 UTC, KAAM vertical 1-4 Hz "
                    "(seconds after origin)", fontsize=10)
    # (b) candidate, three components, 2-8 Hz
    t1 = UTCDateTime("2014-03-08T00:26:00")
    w0 = UTCDateTime("2014-03-08T" + res["prediction"]["window_utc"][0][-8:]) - t1
    w1 = UTCDateTime("2014-03-08T" + res["prediction"]["window_utc"][1][-8:]) - t1
    for a, cha in zip(ax[1:], ("BHZ", "BHN", "BHE")):
        tr = look.trace(f"GE.KAAM..{cha}", t1, 480, 2, 8)
        a.plot(tr.times(), tr.data, lw=0.4, color="k")
        a.axvspan(w0, w1, color="orange", alpha=0.3)
        a.set_ylabel(cha)
    ax[1].set_title("8 March 2014, KAAM 2-8 Hz, seconds after 00:26:00 UTC. Orange: when the 01:34:50 HA01 wavefront "
                    "should have passed KAAM (from published bearing, time and speed)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "kaam.png", dpi=110)
    plt.close(fig)


def map_fig():
    lats, lons = seis.arc_points(*scan.ARC_LAT)
    fig, ax = plt.subplots(figsize=(10, 7.5))
    ax.plot(lons, lats, color="r", lw=2, label="7th arc (fuel-feasible part scanned)")
    for k in ("AIS", "COCO", "XMIS", "DGAR", "RER", "PAF", "NWAO", "KAAM", "MSEY", "PALK"):
        la, lo = scan.STATIONS[k][4:6]
        ax.plot(lo, la, "k^", ms=7)
        ax.text(lo + 0.8, la + 0.5, k, fontsize=8)
    ha = kaam.HA01
    ax.plot(ha[1], ha[0], "bs", ms=8)
    ax.text(ha[1] - 9, ha[0] - 2.3, "HA01 (not public)", fontsize=8, color="b")
    for brg, ls in ((300.85, ":"), (301.6, "-"), (302.35, ":")):
        pts = [G.Direct(ha[0], ha[1], brg, r * 1000.0) for r in range(0, 7600, 100)]
        ax.plot([p["lon2"] for p in pts], [p["lat2"] for p in pts], color="b", lw=0.8, ls=ls,
                label="HA01 bearing 301.6 +- 0.75 deg" if ls == "-" else None)
    ax.plot(69.31, 2.11, "b*", ms=14, label="Curtin/ATSB fix, 00:25:13 UTC")
    ax.plot(77.22, -5.93, "bo", mfc="none", ms=8, label="Curtin two-receiver fix (2014)")
    ax.plot(kaam.MAIN["lon"], kaam.MAIN["lat"], "g*", ms=14, label="Mw 5.1 earthquake 17 h earlier")
    ax.set_xlim(50, 122)
    ax.set_ylim(-52, 12)
    ax.set_xlabel("longitude E")
    ax.set_ylabel("latitude")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower left")
    ax.set_title("Open seismometers used, the 7th arc, and the 01:34:50 UTC hydroacoustic signal")
    fig.tight_layout()
    fig.savefig(FIG / "map.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    arc_scan()
    kaam_fig()
    map_fig()
