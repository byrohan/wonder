"""Which candidate routes would have left a lasting contrail, where, and where would it be at the next satellite pass?

For the best route ending in each 1-degree band of the 7th arc, the ground track from 19:41 to 00:19 UTC is
sampled every minute and tested at several flight levels for contrail formation (Schmidt-Appleman) and
persistence (ERA5 relative humidity over ice).  Persistent pieces are then carried with the ERA5 wind to the
time of the next public high-resolution image.   Output: results/contrail_routes.json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import contrail as C
import paths

HERE = Path(__file__).resolve().parent
FLS = [300, 320, 340, 350, 360, 380, 400]
T_NAMES = ["arc2", "arc3", "arc4", "arc5", "arc6", "arc7"]
RHI_MIN = float(sys.argv[1]) if len(sys.argv) > 1 and __name__ == "__main__" else 0.95   # ERA5 runs dry near saturation; 0.85 is the looser test


def track(route, step=60.0):
    ts = np.array([paths.T[n] for n in T_NAMES])
    pts = np.array(route["pts"])
    t = np.arange(ts[0], ts[-1] + 1, step)
    return t, np.interp(t, ts, pts[:, 0]), np.interp(t, ts, pts[:, 1])


def advect(F, cube_cache, fl, t0, lat, lon, t1, dt=600.0):
    """Carry an air parcel at flight level fl from t0 to t1 with the ERA5 wind (pressure level held)."""
    cb = cube_cache[fl]
    la, lo, t = np.array([lat]), np.array([lon]), t0
    while t < t1 - 1e-6:
        h = min(dt, t1 - t)
        u, v, _, _ = paths.sample(cb, t + h / 2, la, lo)
        la = la + np.degrees(v * h / 6371000.0)
        lo = lo + np.degrees(u * h / (6371000.0 * np.cos(np.radians(la))))
        t += h
    return float(la[0]), float(lo[0])


def main():
    post = json.loads((HERE / "results" / "posterior.json").read_text())
    allr = json.loads((HERE / "results" / "paths.json").read_text())["routes"]
    atm = paths.Atmos()
    ds = atm.ds
    cubes = {fl: atm.cube(fl) for fl in FLS}
    lev = atm.lev
    # humidity cubes at each flight level
    hum = {}
    for fl in FLS:
        p = paths.isa_pressure_hpa(fl)
        i = int(np.clip(np.searchsorted(lev, p) - 1, 0, len(lev) - 2))
        w = (math.log(p) - math.log(lev[i])) / (math.log(lev[i + 1]) - math.log(lev[i]))
        q = (1 - w) * ds.specific_humidity.values[:, i] + w * ds.specific_humidity.values[:, i + 1]
        hum[fl] = dict(cubes[fl], u=q, v=q)                  # reuse the sampler: 'u' slot carries q
    out = []
    print("end lat | route used        | km of lasting contrail by flight level (whole 19:41-00:19 leg / last 60 min)")
    for band in range(-26, -43, -1):
        cand = [r for r in allr if band - 0.5 <= r["end_lat"] < band + 0.5 and r["mach0"] <= 0.87]
        if not cand:
            continue
        r = min(cand, key=lambda x: x["chi2"])
        t, la, lo = track(r)
        row, rec = [], {"end_lat": r["end_lat"], "end_lon": r["end_lon"], "mode": r["mode"], "fit_fl": r["fl"], "chi2": r["chi2"], "levels": {}}
        seg_km = np.r_[0.0, np.hypot(np.diff(la) * 111.2, np.diff(lo) * 111.2 * np.cos(np.radians(la[1:])))]
        for fl in FLS:
            p = paths.isa_pressure_hpa(fl)
            persist = np.zeros(len(t), bool)
            rh = np.zeros(len(t))
            for k in range(len(t)):
                _, _, T, _ = paths.sample(cubes[fl], t[k], la[k:k + 1], lo[k:k + 1])
                q = paths.sample(hum[fl], t[k], la[k:k + 1], lo[k:k + 1])[0]
                rh[k] = float(C.rhi(T[0], q[0], p))
                forms, _ = C.sac_threshold(T[0], q[0], p)
                persist[k] = bool(forms) and rh[k] >= RHI_MIN
            last = t >= t[-1] - 3600
            pieces = []
            k = 0
            while k < len(t):
                if persist[k]:
                    j = k
                    while j + 1 < len(t) and persist[j + 1]:
                        j += 1
                    pieces.append({"t0": float(t[k]), "t1": float(t[j]), "lat0": float(la[k]), "lon0": float(lo[k]),
                                   "lat1": float(la[j]), "lon1": float(lo[j]), "rhi_max": float(rh[k:j + 1].max())})
                    k = j + 1
                else:
                    k += 1
            rec["levels"][fl] = {"km_total": float(seg_km[persist].sum()), "km_last60": float(seg_km[persist & last].sum()),
                                 "rhi_max_last60": float(rh[last].max()), "pieces": pieces}
            row.append(f"FL{fl}: {seg_km[persist].sum():4.0f}/{seg_km[persist & last].sum():3.0f}")
        out.append(rec)
        print(f"{r['end_lat']:7.2f} | {r['mode']:<4} FL{r['fl']} chi2 {r['chi2']:5.1f} | " + "  ".join(row))
    (HERE / "results" / "contrail_routes.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
