"""Quick-look plots: band-passed traces for chosen stations and a time window.

    python look.py OUT.png 2014-03-08T01:10:00 900 2 8 G.AIS.00.BHZ AU.XMIS..BHZ ...
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from obspy import UTCDateTime, read

import seis


def trace(code, t0, dur, f1, f2):
    net, sta, loc, cha = code.split(".")
    st = read(str(seis.DATA / f"{net}.{sta}.{loc}.{cha}.{t0.strftime('%Y%m%d')}.mseed"))
    st.merge(fill_value=0)
    tr = st[0]
    tr.trim(t0 - 120, t0 + dur + 120)
    tr.detrend("demean")
    tr.taper(0.02)
    tr.filter("bandpass", freqmin=f1, freqmax=min(f2, 0.45 * tr.stats.sampling_rate), corners=4, zerophase=True)
    tr.trim(t0, t0 + dur)
    return tr


if __name__ == "__main__":
    out, t0, dur, f1, f2 = sys.argv[1], UTCDateTime(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    codes = sys.argv[6:]
    fig, axes = plt.subplots(len(codes), 1, figsize=(13, 1.7 * len(codes)), sharex=True)
    for ax, code in zip(np.atleast_1d(axes), codes):
        tr = trace(code, t0, dur, f1, f2)
        ax.plot(tr.times(), tr.data, lw=0.4, color="k")
        ax.set_ylabel(code, fontsize=7, rotation=0, ha="right")
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3)
    np.atleast_1d(axes)[-1].set_xlabel(f"seconds after {t0} ({f1}-{f2} Hz)")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
