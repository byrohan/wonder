"""Test the 01:34 UTC Cape Leeuwin hydrophone signal against open island seismometers.

Published observation (not re-measured here, the hydrophone data are not public):
  CTBTO HA01 (Cape Leeuwin) received a low-frequency signal at 01:34:50 UTC on
  8 March 2014 from bearing 301.6 deg (Duncan, Gavrilov, McCauley, Curtin CMST;
  Kadri et al. 2017 Sci. Rep. 7:13854 give 01:34:40 UTC and 301.4-301.7 deg).

Every source consistent with that observation lies on the 301.6 deg geodesic from
HA01 at some range D, with origin time T0 = 01:34:50 - D / c. For each D we predict
when the same ocean-borne sound (T) and, were the source an earthquake, its P and S
body waves would reach each open seismometer, and read the envelope z-scores there.
The same reading for other, wrong, HA01 arrival times gives the control distribution.

    python curtin.py       # writes results/curtin_scan.csv, results/curtin_summary.json
"""
import csv
import json

import numpy as np
from geographiclib.geodesic import Geodesic
from obspy.taup import TauPyModel

import scan
import seis

G = Geodesic.WGS84
HA01 = (-34.8929, 114.1539)
T_HA01 = seis.sec(2014, 3, 8, 1, 34, 50)
BEARINGS = (300.6, 301.6, 302.6)
RANGES = np.arange(200, 7001, 20)          # km from HA01
SETS = {"near3": ["AIS", "COCO", "XMAS"], "island5": ["AIS", "COCO", "XMAS", "DGAR", "RER"],
        "carlsberg4": ["KAAM", "DGAR", "MSEY", "PALK"]}
STN = ["AIS", "COCO", "XMAS", "DGAR", "RER", "KAAM", "MSEY", "PALK"]
_FILT = {}


def geometry(bearing):
    """Per range: source position and travel times (s) of T, P, S to each station."""
    model = TauPyModel("iasp91")
    pts, tt = [], {k: {"T": [], "P": [], "S": []} for k in STN}
    for d in RANGES:
        r = G.Direct(HA01[0], HA01[1], bearing, d * 1000.0)
        pts.append((r["lat2"], r["lon2"]))
        for k in STN:
            la, lo = scan.coords(k)
            dk = G.Inverse(r["lat2"], r["lon2"], la, lo)["s12"] / 1000.0
            tt[k]["T"].append(dk / scan.C_T)
            deg = dk / 111.195
            p = model.get_travel_times(10.0, deg, ["P", "p", "Pn"])
            s = model.get_travel_times(10.0, deg, ["S", "s", "Sn"])
            tt[k]["P"].append(p[0].time if p else np.nan)
            tt[k]["S"].append(s[0].time if s else np.nan)
    return pts, {k: {ph: np.array(v) for ph, v in d.items()} for k, d in tt.items()}


def read(zf, t, half):
    """Max z in [t-half, t+half] using precomputed max-filtered series (dict half->array)."""
    i = int(round(t))
    if i < 0 or i >= seis.NSEC:
        return 0.0
    return float(zf[half][i])


def evaluate(z, tt, t_ha, phase, names):
    """Stack over stations for every range; returns array over RANGES."""
    from scipy import ndimage
    out = np.zeros(len(RANGES))
    for k in names:
        cache = _FILT.setdefault((id(z), k), {})
        for j, d in enumerate(RANGES):
            t0 = t_ha - d / scan.C_T
            tk = tt[k][phase][j]
            if not np.isfinite(tk):
                continue
            half = scan.tol_of(tk + d / scan.C_T) if phase == "T" else 15
            if half not in cache:
                zz = np.nan_to_num(np.clip(z[k], 0, scan.CLIP)).astype(np.float32)
                cache[half] = ndimage.maximum_filter1d(zz, size=2 * half + 1, mode="constant")
            out[j] += read(cache, t0 + tk, half)
    return out


def main(mask=False):
    tag = "_masked" if mask else ""
    z = scan.load_z(mask=mask)
    rng = np.random.default_rng(370)
    summary = {"ha01_arrival_utc": "2014-03-08T01:34:50", "c_t_km_s": scan.C_T,
               "masked_identified_local_signals": mask, "bearings": {}}
    rows = []
    # control HA01 arrival times: anywhere in the week except +-3 h of the real one
    ctrl_t = rng.integers(8000, seis.NSEC - 8000, 3000)
    ctrl_t = ctrl_t[np.abs(ctrl_t - T_HA01) > 3 * 3600]
    for b in BEARINGS:
        pts, tt = geometry(b)
        ent = {}
        for phase in ("T", "P", "S"):
            for sname, names in SETS.items():
                obs = evaluate(z, tt, T_HA01, phase, names)
                ctrl = np.array([evaluate(z, tt, t, phase, names).max() for t in ctrl_t[:600]])
                j = int(np.argmax(obs))
                ent[f"{phase}_{sname}"] = dict(
                    best_stack=round(float(obs[j]), 2), best_range_km=int(RANGES[j]),
                    best_lat=round(pts[j][0], 2), best_lon=round(pts[j][1], 2),
                    best_origin_utc=seis.hms(T_HA01 - RANGES[j] / scan.C_T),
                    p_empirical=round(float((1 + np.sum(ctrl >= obs[j])) / (1 + len(ctrl))), 4),
                    control_p95=round(float(np.percentile(ctrl, 95)), 2), n_control=int(len(ctrl)))
                if b == 301.6:
                    for jj, d in enumerate(RANGES):
                        rows.append(dict(bearing=b, phase=phase, set=sname, range_km=int(d),
                                         lat=round(pts[jj][0], 3), lon=round(pts[jj][1], 3),
                                         origin_utc=seis.hms(T_HA01 - d / scan.C_T), stack=round(float(obs[jj]), 2)))
        summary["bearings"][str(b)] = ent
        print(b, {k: (v['best_stack'], v['best_range_km'], v['p_empirical']) for k, v in ent.items()}, flush=True)
    # where the bearing meets the 7th arc, and the origin time that would require
    lats, lons = seis.arc_points(-41, -12, 0.02)
    best = None
    for d in np.arange(200, 4000, 1.0):
        r = G.Direct(HA01[0], HA01[1], 301.6, d * 1000.0)
        i = int(np.argmin(np.abs(lats - r["lat2"])))
        gap = abs(lons[i] - r["lon2"])
        if best is None or gap < best[0]:
            best = (gap, d, r["lat2"], r["lon2"])
    _, d, la, lo = best
    need = T_HA01 - d / scan.C_T
    summary["arc_crossing"] = dict(range_km=round(float(d), 1), lat=round(la, 3), lon=round(lo, 3),
                                   origin_needed_utc=seis.hms(need),
                                   minutes_after_last_transmission=round((need - scan.T_LAST) / 60, 1))
    scan.RES.mkdir(exist_ok=True)
    (scan.RES / f"curtin_summary{tag}.json").write_text(json.dumps(summary, indent=1))
    with open(scan.RES / f"curtin_scan{tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(summary["arc_crossing"]))


if __name__ == "__main__":
    main()
    main(mask=True)
