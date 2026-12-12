"""A second, range-sensitive receiver for the 01:34:50 UTC HA01 signal: Minicoy (IN.MNC).

KAAM lies almost on the HA01 bearing, so the time the wavefront passes it says
nothing about how far along the bearing the source was. Minicoy (8.28 N 73.06 E,
860 km north of KAAM) is well off the bearing: its predicted arrival moves by about
70 s per 100 km of source range. If the KAAM burst at 00:30:07 UTC is the HA01
wavefront, Minicoy should show a burst at the time set by the source range, and the
pair of times would locate the source independently of the hydrophones.

1. Positive control: P, S, T of the Mw 5.1 Carlsberg Ridge earthquake at MNC.
2. Prediction for the official fix (+-2 sd along the bearing, 1.480-1.492 km/s)
   and what MNC shows there, ranked against the week.
3. Joint KAAM + MNC stack over every source range 5,600-7,600 km on the bearing,
   ranked against every other possible HA01 arrival second of the week.

    python minicoy.py     # writes results/minicoy.json
"""
import json

import numpy as np
from obspy.taup import TauPyModel
from scipy import ndimage

import kaam
import scan
import seis

G = kaam.G
RANGES = np.arange(5600, 7601, 10)
SPEEDS = (1.480, 1.486, 1.492)
TOL = 20
BANDS = {"2-8Hz": (2.0, 8.0), "4-16Hz": (4.0, 16.0)}


def z_gap_aware(net, sta, loc, cha, band):
    """Like seis.zscore, but the running median/MAD ignore missing data.

    MNC has 23 gaps of ~16 minutes in the week; seis.zscore fills gaps with a constant,
    which collapses the MAD next to each gap and inflates z there.
    """
    cache = seis.DATA / f"zg_{net}.{sta}.{cha}_{band[0]:g}-{band[1]:g}.npy"
    if cache.exists():
        return np.load(cache)
    lg = np.log10(seis.nan_boxcar(seis.band_power(net, sta, loc, cha, band), 10))
    lg[~np.isfinite(lg)] = np.nan
    xd = lg[::10]

    def med(w):
        ok = np.isfinite(w)
        return np.median(w[ok]) if ok.sum() >= 60 else np.nan

    m = ndimage.generic_filter(xd, med, size=181, mode="nearest")
    d = ndimage.generic_filter(np.abs(xd - m), med, size=181, mode="nearest")
    t = np.arange(len(lg))
    ok = np.isfinite(m) & np.isfinite(d)
    mf = np.interp(t, t[::10][ok], m[ok])
    df = np.interp(t, t[::10][ok], d[ok])
    z = (lg - mf) / (1.4826 * np.maximum(df, 1e-3))
    bad = ~np.isfinite(np.interp(t, t[::10], np.where(ok, 0.0, np.nan)))
    z[bad] = np.nan
    np.save(cache, z)
    return z


def arrival(r, c, name, bearing=301.6):
    p = G.Direct(kaam.HA01[0], kaam.HA01[1], bearing, r * 1000.0)
    d = G.Inverse(p["lat2"], p["lon2"], *scan.coords(name))["s12"] / 1000.0
    return kaam.T_HA01 - r / c + d / c, (p["lat2"], p["lon2"]), d


def zf(z, half=TOL):
    zz = np.nan_to_num(np.clip(z, 0, scan.CLIP)).astype(np.float32)
    return ndimage.maximum_filter1d(zz, size=2 * half + 1, mode="constant")


def dawn_rank(series, i, half=1800):
    """Rank against the same +-30 min of the day on the other six days (both islands wake at this hour)."""
    vals = []
    for k in range(-3, 4):
        j = i + k * 86400
        if k and half + 9000 < j < seis.NSEC - half - 9000:
            vals.append(series[j - half:j + half + 1])
    v = np.concatenate(vals)
    return dict(p=round(float((1 + np.sum(v >= series[i])) / (1 + len(v))), 4), n_days=len(vals),
                day_maxima=[round(float(x.max()), 2) for x in vals])


def frac_rank(series, obs, valid):
    s = series[valid]
    return float((1 + np.sum(s >= obs)) / (1 + len(s)))


def main():
    net, sta, loc, cha = scan.STATIONS["MNC"][:4]
    zM = {b: z_gap_aware(net, sta, loc, cha, v) for b, v in BANDS.items()}
    zK = scan.load_z((2.0, 8.0))["KAAM"]
    out = {"mnc_coverage_week": round(float(np.isfinite(zM["2-8Hz"]).mean()), 4)}
    a, b = int(seis.sec(2014, 3, 8)), int(seis.sec(2014, 3, 8, 2))
    out["mnc_coverage_8mar_0000_0200"] = round(float(np.isfinite(zM["2-8Hz"][a:b]).mean()), 4)

    # 1. positive control
    model = TauPyModel("iasp91")
    la, lo = scan.coords("MNC")
    d = G.Inverse(kaam.MAIN["lat"], kaam.MAIN["lon"], la, lo)["s12"] / 1000.0
    ctl = {"dist_km": round(d)}
    for ph, half in (("P", 20), ("S", 25), ("T", 90)):
        tt = d / scan.C_T if ph == "T" else model.get_travel_times(15.0, d / 111.195, [ph, ph.lower(), ph + "n"])[0].time
        i = int(kaam.MAIN["t0"] + tt)
        for name, z in zM.items():
            w = z[i - half:i + half + 1]
            cov = float(np.isfinite(w).mean())
            if cov == 0:      # MNC has a 16-minute gap, 07:36:14-07:52:08 UTC, over the P and S waves
                ctl[f"{ph}_{name}"] = dict(predicted_utc=seis.hms(i), z_max=None, window_coverage=0.0)
                continue
            ctl[f"{ph}_{name}"] = dict(predicted_utc=seis.hms(i), z_max=round(float(np.nanmax(w)), 1),
                                       at_utc=seis.hms(i - half + int(np.nanargmax(w))), window_coverage=round(cov, 2))
    # the T-phase coda after the gap: first 5 minutes of data from 07:52:08
    g0 = int(seis.sec(2014, 3, 7, 7, 52, 20))
    ctl["T_coda_after_gap"] = {n: dict(z_max=round(float(np.nanmax(z[g0:g0 + 300])), 1),
                                       at_utc=seis.hms(g0 + int(np.nanargmax(z[g0:g0 + 300])))) for n, z in zM.items()}
    out["positive_control_mw5.1"] = ctl

    # 2. the official fix
    t_fix, pos, dk = arrival(kaam.FIX_RANGE, kaam.C_PUB, "MNC")
    ts = [arrival(kaam.FIX_RANGE + s * 2 * kaam.SD_ALONG_KM, c, "MNC")[0] for s in (-1, 1) for c in SPEEDS]
    w0, w1 = int(min(ts)) - 10, int(max(ts)) + 11
    fix = dict(mnc_dist_km=round(dk), predicted_utc=seis.hms(t_fix), window_utc=[seis.hms(w0), seis.hms(w1)],
               window_s=w1 - w0, sensitivity_s_per_100km=round(
                   (arrival(kaam.FIX_RANGE + 50, kaam.C_PUB, "MNC")[0] - arrival(kaam.FIX_RANGE - 50, kaam.C_PUB, "MNC")[0]), 1))
    L = w1 - w0
    for name, z in zM.items():
        w = z[w0:w1]
        obs = float(np.nanmax(w))
        starts = np.arange(w0 % L, seis.NSEC - L, L)
        starts = starts[(starts + L <= w0) | (starts >= w1)]
        m = np.array([np.nanmax(z[s:s + L]) if np.isfinite(z[s:s + L]).mean() > 0.5 else np.nan for s in starts])
        m = m[np.isfinite(m)]
        fix[name] = dict(z_max=round(obs, 2), at_utc=seis.hms(w0 + int(np.nanargmax(w))),
                         p_empirical=round(float((1 + np.sum(m >= obs)) / (1 + len(m))), 4), n_control=int(len(m)))
    out["official_fix_at_mnc"] = fix
    # what MNC recorded 00:20-00:45, with the source range each burst would imply
    tab = [(arrival(r, kaam.C_PUB, "MNC")[0], r) for r in RANGES]
    tt_, rr_ = np.array([t for t, _ in tab]), np.array([r for _, r in tab])
    order = np.argsort(tt_)
    lst = []
    for name, z in zM.items():
        for s, e, zm in kaam.bursts(z, 4.0):
            if seis.sec(2014, 3, 8, 0, 20) <= s <= seis.sec(2014, 3, 8, 0, 45):
                imp = float(np.interp(s, tt_[order], rr_[order])) if tt_.min() <= s <= tt_.max() else None
                lst.append(dict(band=name, start_utc=seis.hms(s), dur_s=int(e - s + 1), z_max=round(zm, 1),
                                implied_range_km=None if imp is None else round(imp)))
    out["mnc_bursts_0020_0045_z4"] = lst
    hod = np.zeros(24, int)
    for s_, e_, _ in kaam.bursts(zM["2-8Hz"], 5.0):
        hod[int(s_ // 3600) % 24] += 1
    out["mnc_bursts_z5_by_utc_hour_2-8Hz"] = hod.tolist()
    day_counts = {}
    for dd in range(5, 12):
        t0_, t1_ = seis.sec(2014, 3, dd, 0, 15), seis.sec(2014, 3, dd, 0, 45)
        day_counts[f"03-{dd:02d}"] = int(sum(t0_ <= s_ <= t1_ for s_, _, _ in kaam.bursts(zM["2-8Hz"], 5.0)))
    out["mnc_bursts_z5_0015_0045_each_day"] = day_counts
    out["mnc_bursts_per_hour_week_z5"] = {n: round(len(kaam.bursts(z, 5.0)) / (np.isfinite(z).sum() / 3600), 2) for n, z in zM.items()}

    # 3. joint KAAM + MNC stack along the bearing
    fK = zf(zK)
    valid = np.zeros(seis.NSEC, bool)
    valid[9000:seis.NSEC - 9000] = True
    valid[int(kaam.T_HA01) - 3 * 3600:int(kaam.T_HA01) + 3 * 3600] = False
    joint = {}
    for name, z in zM.items():
        fM = zf(z)
        best = np.full(seis.NSEC, -1.0, dtype=np.float32)
        arg = np.zeros(seis.NSEC, dtype=np.int32)
        only_m = np.full(seis.NSEC, -1.0, dtype=np.float32)
        for j, r in enumerate(RANGES):
            oK = int(round(arrival(r, kaam.C_PUB, "KAAM")[0] - kaam.T_HA01))
            oM = int(round(arrival(r, kaam.C_PUB, "MNC")[0] - kaam.T_HA01))
            s = np.roll(fK, -oK) + np.roll(fM, -oM)       # negative offsets: arrivals precede HA01
            upd = s > best
            best[upd] = s[upd]
            arg[upd] = j
            only_m = np.maximum(only_m, np.roll(fM, -oM))
        i = int(kaam.T_HA01)
        r_best = int(RANGES[arg[i]])
        pb = arrival(r_best, kaam.C_PUB, "KAAM")
        joint[name] = dict(observed=round(float(best[i]), 2), best_range_km=r_best,
                           best_lat=round(pb[1][0], 2), best_lon=round(pb[1][1], 2),
                           kaam_time_utc=seis.hms(pb[0]), mnc_time_utc=seis.hms(arrival(r_best, kaam.C_PUB, "MNC")[0]),
                           p_fraction_of_week=round(frac_rank(best, best[i], valid), 4),
                           control_p95=round(float(np.percentile(best[valid], 95)), 2),
                           p_same_hour_other_days=dawn_rank(best, i),
                           mnc_only_observed=round(float(only_m[i]), 2),
                           mnc_only_p=round(frac_rank(only_m, only_m[i], valid), 4))
    out["joint_kaam_mnc_along_bearing"] = joint
    (scan.RES / "minicoy.json").write_text(json.dumps(out, indent=1, default=lambda o: o.item()))
    print(json.dumps(out, indent=1, default=lambda o: o.item()))


if __name__ == "__main__":
    main()
