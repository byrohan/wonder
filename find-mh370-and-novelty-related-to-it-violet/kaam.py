"""The Maldives station KAAM and the 01:34:50 UTC HA01 signal.

1. Positive control. The catalogued Carlsberg Ridge earthquake of 2014-03-07 07:40:39
   UTC (GCMT Mw 5.1, ISC 2.31 N 66.88 E), 715 km from KAAM: read P, S and the
   ocean-borne T phase at KAAM and the other stations.
2. Prediction made from published numbers only. If the HA01 signal (01:34:50 UTC,
   bearing 301.6 deg, group speed 1.486 km/s; Curtin CMST) came from anywhere on that
   bearing beyond the Maldives, the same wavefront passes KAAM at a time that barely
   depends on the source range. Compute that time for the official fix and for
   +-2 sd along the bearing, then look at KAAM there.
3. Chance. Count comparable KAAM bursts over the whole week and convert to the
   probability of one falling in the predicted window.

    python kaam.py        # writes results/kaam.json
"""
import json

import numpy as np
from geographiclib.geodesic import Geodesic
from obspy.taup import TauPyModel

import scan
import seis

G = Geodesic.WGS84
HA01 = (-34.8929, 114.1539)
T_HA01 = seis.sec(2014, 3, 8, 1, 34, 50)
C_PUB = 1.486                      # km/s, Curtin's modelled group speed
FIX_RANGE = 6207.0                 # km along 301.6 deg = 2.10 N 69.38 E (official fix 2.11 N 69.31 E)
SD_ALONG_KM = 130.0                # major-axis sd of the published covariance (1.17 deg)
MAIN = dict(lat=2.3131, lon=66.8818, t0=seis.sec(2014, 3, 7, 7, 40, 39.48))


def bursts(z, thr):
    w = np.where(np.isfinite(z), z, -9)
    idx = np.where(w >= thr)[0]
    groups = []
    for i in idx:
        if groups and i - groups[-1][-1] <= 20:
            groups[-1].append(i)
        else:
            groups.append([i])
    return [(g[0], g[-1], float(w[g].max())) for g in groups]


def kaam_time(range_km, c):
    r = G.Direct(HA01[0], HA01[1], 301.6, range_km * 1000.0)
    kla, klo = scan.coords("KAAM")
    d = G.Inverse(r["lat2"], r["lon2"], kla, klo)["s12"] / 1000.0
    return T_HA01 - range_km / c + d / c, (r["lat2"], r["lon2"]), d


def main():
    z = scan.load_z((2.0, 8.0))
    z14 = scan.load_z((1.0, 4.0))
    model = TauPyModel("iasp91")
    out = {}

    # 1. positive control
    ctl = {}
    for k in ("KAAM", "PALK", "DGAR", "MSEY", "RER", "COCO"):
        la, lo = scan.coords(k)
        d = G.Inverse(MAIN["lat"], MAIN["lon"], la, lo)["s12"] / 1000.0
        ent = {"dist_km": round(d)}
        for ph, half in (("P", 20), ("S", 25), ("T", 60)):
            if ph == "T":
                tt = d / scan.C_T
            else:
                arr = model.get_travel_times(15.0, d / 111.195, [ph, ph.lower(), ph + "n"])
                tt = arr[0].time
            i = int(MAIN["t0"] + tt)
            for name, zz in (("2-8Hz", z), ("1-4Hz", z14)):
                w = zz[k][i - half:i + half + 1]
                ent[f"{ph}_{name}"] = dict(predicted_utc=seis.hms(i), z_max=round(float(np.nanmax(w)), 1),
                                           at_utc=seis.hms(i - half + int(np.nanargmax(w))))
        ctl[k] = ent
    out["positive_control_mw5.1_carlsberg_2014-03-07T07:40:39"] = ctl
    bearing = G.Inverse(HA01[0], HA01[1], MAIN["lat"], MAIN["lon"])
    out["mainshock_vs_fix"] = dict(
        bearing_from_ha01=round(bearing["azi1"] % 360, 2), range_from_ha01_km=round(bearing["s12"] / 1000),
        km_from_official_fix=round(G.Inverse(MAIN["lat"], MAIN["lon"], 2.11, 69.31)["s12"] / 1000),
        hours_before_fix_origin=round((seis.sec(2014, 3, 8, 0, 25, 13.3) - MAIN["t0"]) / 3600, 2))

    # 2. prediction from published numbers
    t_fix, pos, d = kaam_time(FIX_RANGE, C_PUB)
    lo_t = min(kaam_time(FIX_RANGE + s * 2 * SD_ALONG_KM, c)[0] for s in (-1, 1) for c in (1.480, C_PUB, 1.492))
    hi_t = max(kaam_time(FIX_RANGE + s * 2 * SD_ALONG_KM, c)[0] for s in (-1, 1) for c in (1.480, C_PUB, 1.492))
    pred = dict(at_official_fix_utc=seis.hms(t_fix), fix_on_bearing=[round(pos[0], 2), round(pos[1], 2)],
                kaam_dist_km=round(d), window_utc=[seis.hms(lo_t), seis.hms(hi_t)],
                window_s=round(hi_t - lo_t), table=[])
    for rng in (5000, 5400, 5800, 6000, 6207, 6600, 7000, 7400):
        t, p, dk = kaam_time(rng, C_PUB)
        pred["table"].append(dict(range_km=rng, lat=round(p[0], 2), lon=round(p[1], 2),
                                  kaam_dist_km=round(dk), kaam_arrival_utc=seis.hms(t)))
    out["prediction"] = pred

    # 3. observation and chance
    zk = z["KAAM"]
    a, b = int(lo_t), int(hi_t) + 1
    w = zk[a:b]
    obs = dict(z_max=round(float(np.nanmax(w)), 2), at_utc=seis.hms(a + int(np.nanargmax(w))),
               seconds_from_fix_prediction=round(a + int(np.nanargmax(w)) - t_fix, 1))
    hours = np.isfinite(zk).sum() / 3600
    thr = np.floor(obs["z_max"] * 2) / 2
    bl = bursts(zk, thr)
    rate = len(bl) / hours
    # local rate: the 24 h before the window
    local = [x for x in bl if a - 86400 <= x[0] < a]
    obs.update(threshold=thr, bursts_in_week=len(bl), rate_per_hour=round(rate, 2),
               p_chance_in_window=round(float(1 - np.exp(-rate * (b - a) / 3600)), 4),
               local_rate_per_hour_prev_24h=round(len(local) / 24, 2),
               p_chance_local_rate=round(float(1 - np.exp(-len(local) / 24 * (b - a) / 3600)), 4))
    # direct empirical version: fraction of equal-length windows in the week holding a burst this large
    L = b - a
    starts = np.arange(a % L, seis.NSEC - L, L)
    starts = starts[(starts + L <= a) | (starts >= b)]
    m = np.array([np.nanmax(zk[s:s + L]) if np.isfinite(zk[s:s + L]).mean() > 0.5 else np.nan for s in starts])
    m = m[np.isfinite(m)]
    obs["p_empirical_equal_windows"] = round(float((1 + np.sum(m >= obs["z_max"])) / (1 + len(m))), 4)
    obs["n_control_windows"] = int(len(m))
    obs["stations_examined_for_T"] = 5
    obs["p_after_5_station_trials"] = round(float(1 - (1 - obs["p_empirical_equal_windows"]) ** 5), 3)
    out["kaam_observation"] = obs
    # if instead the source sat at the catalogued mainshock epicentre
    dm = G.Inverse(MAIN["lat"], MAIN["lon"], *scan.coords("KAAM"))["s12"] / 1000
    dh = G.Inverse(MAIN["lat"], MAIN["lon"], *HA01)["s12"] / 1000
    out["if_source_at_mainshock_epicentre"] = dict(
        kaam_arrival_utc=seis.hms(T_HA01 - dh / C_PUB + dm / C_PUB),
        mismatch_with_burst_s=round((a + int(np.nanargmax(w))) - (T_HA01 - dh / C_PUB + dm / C_PUB)),
        bearing_mismatch_deg=round(301.6 - bearing["azi1"] % 360, 2))
    (scan.RES / "kaam.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "prediction"}, indent=1))
    print(json.dumps(out["prediction"], indent=1))


if __name__ == "__main__":
    main()
