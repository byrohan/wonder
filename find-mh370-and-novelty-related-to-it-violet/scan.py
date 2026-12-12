"""Delay-and-stack search along the 7th arc for an ocean-borne (T-phase) arrival.

Hypothesis family: an impulsive source on the 7th arc (sea level, BTO 18,400 us)
at latitude L and origin time T0 radiates sound that travels in the ocean sound
channel at C_T km/s and converts to ground motion at an island seismometer.
For each (L, T0) we sum, over stations, the largest robust z-score of the 2-8 Hz
envelope inside a tolerance window around the predicted arrival.

The same statistic is evaluated for every origin second of 5-11 March 2014, so
the target window (just after the last satellite transmission at 00:19:37 UTC on
8 March) is ranked against thousands of control windows of equal length.

    python scan.py            # writes results/scan_summary*.json and .npy matrices
"""
import json

import numpy as np
from scipy import ndimage

import seis

C_T = 1.48          # km/s, sound-channel axis speed used for predictions
C_FRAC = 0.012      # +-1.2 % speed tolerance (1.462-1.498 km/s)
BASE_TOL = 10       # s, timing slack for conversion point, off-arc offset, smoothing
CLIP = 6.0          # cap on a single station's contribution
RES = seis.HERE / "results"

STATIONS = {
    "AIS": ("G", "AIS", "00", "BHZ", -37.79635, 77.569186),
    "COCO": ("II", "COCO", "10", "BHZ", -12.1901, 96.8349),
    "XMIS": ("AU", "XMIS", "--", "BHZ", -10.4807, 105.652),
    "XMI": ("AU", "XMI", "--", "BHZ", -10.4501, 105.6884),
    "DGAR": ("II", "DGAR", "00", "BHZ", -7.4121, 72.4525),
    "RER": ("G", "RER", "00", "BHZ", -21.1712, 55.73986),
    "PAF": ("G", "PAF", "00", "BHZ", -49.351, 70.210708),
    "NWAO": ("AU", "NWAO", "--", "BHZ", -32.9277, 117.239),
    "KAAM": ("GE", "KAAM", "--", "BHZ", 0.49264, 72.994858),
    "MSEY": ("II", "MSEY", "00", "BHZ", -4.6737, 55.4792),
    "PALK": ("II", "PALK", "10", "BHZ", 7.2728, 80.7022),
    "MNC": ("IN", "MNC", "--", "HHZ", 8.281517, 73.059799),
}
# fuel-feasible part of the arc; south of ~41 S the arc curls west beyond any range estimate
ARC_LAT = (-41.0, -12.0)
SETS = {
    "near3": ["AIS", "COCO", "XMAS"],
    "all6": ["AIS", "COCO", "XMAS", "DGAR", "RER", "PAF"],
    # robustness: the quiet Christmas Island sensor alone (XMAS needs both, and XMI is noisy)
    "near3_xmis": ["AIS", "COCO", "XMIS1"],
    "AIS": ["AIS"], "COCO": ["COCO"], "XMAS": ["XMAS"],
    "DGAR": ["DGAR"], "RER": ["RER"], "PAF": ["PAF"], "NWAO": ["NWAO"],
}
T_LAST = seis.sec(2014, 3, 8, 0, 19, 37)      # final (partial) log-on transmission
TIERS = {"A_impact_within_150s": (T_LAST, T_LAST + 150),
         "B_impact_within_20min": (T_LAST, T_LAST + 1200)}


# Signals identified as NOT ocean-borne, masked in the "_masked" runs (see README):
# Christmas Island 01:16:07-01:17:30 UTC is an impulsive P then S pair 36-38 s apart on
# both island seismometers, i.e. an earthquake within ~450 km of the island; 01:19:30-
# 01:20:30 is its own weak ocean-borne tail.
_XQ = [(seis.sec(2014, 3, 8, 1, 15, 50), seis.sec(2014, 3, 8, 1, 20, 40))]
MASKS = {"XMAS": _XQ, "XMIS1": _XQ}


def load_z(band=(2.0, 8.0), mask=False):
    z = {k: seis.station_z(*v[:4], band=band).copy() for k, v in STATIONS.items()}
    # Two seismometers 4 km apart on Christmas Island: require both where both exist.
    a, b = z.pop("XMIS"), z.pop("XMI")
    both = np.isfinite(a) & np.isfinite(b)
    z["XMAS"] = np.where(both, np.minimum(a, b), np.where(np.isfinite(a), a, b))
    z["XMIS1"] = a.copy()
    if mask:
        for k, spans in MASKS.items():
            for t0, t1 in spans:
                z[k][int(t0):int(t1)] = np.nan
    return z


def coords(name):
    if name in ("XMAS", "XMIS1"):
        return STATIONS["XMIS"][4:6]
    return STATIONS[name][4:6]


def travel(lats, lons, name):
    la, lo = coords(name)
    return np.array([seis.dist_km(y, x, la, lo) / C_T for y, x in zip(lats, lons)])


def tol_of(tt):
    return int(5 * round((BASE_TOL + C_FRAC * tt) / 5))


def stack(z, names, lats, lons, lo=None, hi=None):
    """Return (best statistic over arc latitude, index of best latitude) per origin second.

    With lo/hi given, also return the full latitude x time matrix for that slice.
    """
    n = seis.NSEC
    best = np.full(n, -1.0, dtype=np.float32)
    arg = np.zeros(n, dtype=np.int16)
    tts = {k: travel(lats, lons, k) for k in names}
    filt = {}
    mat = np.zeros((len(lats), hi - lo), dtype=np.float32) if lo is not None else None
    for j in range(len(lats)):
        s = np.zeros(n, dtype=np.float32)
        for k in names:
            tt = tts[k][j]
            half = tol_of(tt)
            if (k, half) not in filt:
                zz = np.nan_to_num(np.clip(z[k], 0, CLIP)).astype(np.float32)
                filt[(k, half)] = ndimage.maximum_filter1d(zz, size=2 * half + 1, mode="constant")
            lag = int(round(tt))
            s[: n - lag] += filt[(k, half)][lag:]
        upd = s > best
        best[upd] = s[upd]
        arg[upd] = j
        if mat is not None:
            mat[j] = s[lo:hi]
    return best, arg, mat, tts


def rank_window(best, t0, t1):
    """Rank the max over [t0,t1) against non-overlapping control windows of equal length."""
    t0, t1 = int(t0), int(t1)
    L = t1 - t0
    obs = float(best[t0:t1].max())
    # usable origin seconds: leave room for the longest lag at the end of the week
    usable = seis.NSEC - 4000
    starts = np.arange(t0 % L, usable - L, L)
    starts = starts[(starts + L <= t0) | (starts >= t1)]
    ctrl = np.array([best[s:s + L].max() for s in starts])
    p = (1 + np.sum(ctrl >= obs)) / (1 + len(ctrl))
    return dict(observed=round(obs, 3), n_control=int(len(ctrl)), p_empirical=round(float(p), 4),
                control_median=round(float(np.median(ctrl)), 3),
                control_p95=round(float(np.percentile(ctrl, 95)), 3),
                control_p99=round(float(np.percentile(ctrl, 99)), 3)), ctrl


def main(band=(2.0, 8.0), tag="", mask=False):
    RES.mkdir(exist_ok=True)
    z = load_z(band, mask)
    lats, lons = seis.arc_points(*ARC_LAT)
    out = {"band_hz": band, "masked_identified_local_signals": mask, "c_t_km_s": C_T, "speed_tolerance": C_FRAC, "clip": CLIP,
           "arc": {"bto_us": 18400, "lat_range": [float(lats[0]), float(lats[-1])],
                   "lon_range": [round(float(lons[0]), 3), round(float(lons[-1]), 3)]},
           "coverage_8mar_0000_0200": {}, "sets": {}}
    a, b = int(seis.sec(2014, 3, 8)), int(seis.sec(2014, 3, 8, 2))
    for k in z:
        out["coverage_8mar_0000_0200"][k] = round(float(np.isfinite(z[k][a:b]).mean()), 4)
        out.setdefault("coverage_week", {})[k] = round(float(np.isfinite(z[k]).mean()), 4)
    lo, hi = int(T_LAST - 600), int(T_LAST + 2400)
    for sname, names in SETS.items():
        best, arg, mat, tts = stack(z, names, lats, lons, lo, hi)
        entry = {}
        for tier, (t0, t1) in TIERS.items():
            r, ctrl = rank_window(best, t0, t1)
            i = int(t0) + int(np.argmax(best[int(t0):int(t1)]))
            r["best_origin_utc"] = seis.hms(i)
            r["best_arc_lat"] = float(lats[arg[i]])
            r["best_arc_lon"] = round(float(lons[arg[i]]), 3)
            # smallest stack that would have ranked in the top 1 % of controls
            entry[tier] = r
        out["sets"][sname] = entry
        np.save(RES / f"mat_{sname}{tag}.npy", mat)
        if sname in ("near3", "all6", "near3_xmis"):
            np.save(RES / f"best_{sname}{tag}.npy", best)
        print(sname, json.dumps(entry))
    out["matrix_window_utc"] = [seis.hms(lo), seis.hms(hi)]
    (RES / f"scan_summary{tag}.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
    main(band=(4.0, 9.0), tag="_4-9Hz")
    main(tag="_masked", mask=True)
    main(band=(4.0, 9.0), tag="_4-9Hz_masked", mask=True)
