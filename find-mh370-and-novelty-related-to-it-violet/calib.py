"""Can open island seismometers hear a real airliner impact or a submarine implosion?

The 7th-arc null (scan.py) means little without knowing what such an event looks
like on these instruments. Two cases with known place and (roughly) known time, run
through the same detector:

  AF447    Airbus A330 ocean impact, 2009-06-01 02:14:28 UTC, 3.066 N 30.562 W
           (BEA final report). Stations: Ascension, Cape Verde, St Helena, Tenerife,
           Riachuelo (Brazil).
  SANJUAN  ARA San Juan, 2017-11-15, 46.12 S 59.69 W (CTBTO; wreck found < 20 km away).
           Heard by CTBTO hydrophones at Ascension (HA10) and Crozet (HA04); CTBTO gives
           the event time as 13:51 GMT. The Argentine Navy quoted 13:31 UTC, so that
           window and every origin second from 13:20 to 14:10 UTC are scanned as well.
           Stations: East Falkland, South Georgia, Tristan da Cunha, Ascension, St Helena
           (AI.ORCD, AI.DSPA, IU.TRQA and II.ASCN.00 return no data for these days).

For each event: per-station z at the predicted T-phase time, the stack over
stations, and its rank against every other window of the same length in three days.

    python calib.py        # fetches ~200 MB into data/calib_*/ ; writes results/calib.json
"""
import datetime as dt
import json

import numpy as np
from scipy import ndimage

import fetch_seismic
import scan
import seis

EVENTS = {
    "AF447": dict(lat=3.0658, lon=-30.5617, days=[dt.date(2009, 5, 31), dt.date(2009, 6, 1), dt.date(2009, 6, 2)],
                  windows={"impact_known_to_seconds": (dt.datetime(2009, 6, 1, 2, 14, 13), dt.datetime(2009, 6, 1, 2, 14, 43))},
                  stations={"ASCN": ("II", "ASCN", "00", "BHZ", -7.9327, -14.3601),
                            "SACV": ("II", "SACV", "00", "BHZ", 14.9702, -23.6085),
                            "SHEL": ("II", "SHEL", "00", "BHZ", -15.9594, -5.7455),
                            "MACI": ("IU", "MACI", "--", "BHZ", 28.2502, -16.5082),
                            "RCBR": ("IU", "RCBR", "00", "BHZ", -5.8274, -35.9014)}),
    "SANJUAN": dict(lat=-46.12, lon=-59.69, days=[dt.date(2017, 11, 14), dt.date(2017, 11, 15), dt.date(2017, 11, 16)],
                    windows={"ctbto_1351_pm90s": (dt.datetime(2017, 11, 15, 13, 49, 30), dt.datetime(2017, 11, 15, 13, 52, 30)),
                             "navy_1331_pm150s": (dt.datetime(2017, 11, 15, 13, 28, 30), dt.datetime(2017, 11, 15, 13, 33, 30)),
                             "all_published_1320_1410": (dt.datetime(2017, 11, 15, 13, 20), dt.datetime(2017, 11, 15, 14, 10))},
                    stations={"EFI": ("II", "EFI", "00", "BHZ", -51.6753, -58.0637),
                              "HOPE": ("II", "HOPE", "00", "BHZ", -54.2836, -36.4879),
                              "TRIS": ("G", "TRIS", "00", "BHZ", -37.0681, -12.3152),
                              "ASCN": ("II", "ASCN", "10", "BHZ", -7.9327, -14.3601),
                              "SHEL": ("II", "SHEL", "00", "BHZ", -15.9594, -5.7455)}),
}


def run(tag, ev):
    seis.EPOCH = dt.datetime.combine(ev["days"][0], dt.time())
    seis.NSEC = len(ev["days"]) * 86400
    seis.DATA = seis.HERE / "data" / f"calib_{tag}"
    seis.DATA.mkdir(parents=True, exist_ok=True)
    fetch_seismic.DATA = seis.DATA
    fetch_seismic.BASES = {}
    z, info = {}, {}
    for k, (net, sta, loc, cha, la, lo) in ev["stations"].items():
        got = [fetch_seismic.fetch(net, sta, loc, cha, d)[1] for d in ev["days"]]
        cache = seis.DATA / f"z_{k}.npy"
        if cache.exists():
            zz = np.load(cache)
        else:
            try:
                zz = seis.zscore(seis.band_power(net, sta, loc, cha))
            except ValueError as e:        # e.g. a channel stored at too low a sample rate for 2-8 Hz
                zz = np.full(seis.NSEC, np.nan)
                got.append(f"unusable: {e}")
            np.save(cache, zz)
        d = seis.dist_km(ev["lat"], ev["lon"], la, lo)
        info[k] = dict(dist_km=round(d), travel_s=round(d / scan.C_T), coverage=round(float(np.isfinite(zz).mean()), 3), fetch=got)
        if info[k]["coverage"] > 0.5:
            z[k] = zz
    n = seis.NSEC
    stack = np.zeros(n, dtype=np.float32)
    per = {}
    for k, zz in z.items():
        tt = info[k]["travel_s"]
        half = scan.tol_of(tt)
        f = ndimage.maximum_filter1d(np.nan_to_num(np.clip(zz, 0, scan.CLIP)).astype(np.float32), size=2 * half + 1, mode="constant")
        s = np.zeros(n, dtype=np.float32)
        s[: n - tt] = f[tt:]
        per[k] = (s, half)
        stack += s
    usable = n - max(i["travel_s"] for i in info.values()) - 600
    out = {"stations": info, "windows": {}}
    for wname, (a, b) in ev["windows"].items():
        t0, t1 = int((a - seis.EPOCH).total_seconds()), int((b - seis.EPOCH).total_seconds())
        L = t1 - t0

        def rank(series):
            obs = float(series[t0:t1].max())
            starts = np.arange(t0 % L + 1800, usable - L, L)
            starts = starts[(starts + L <= t0) | (starts >= t1)]
            c = np.array([series[s:s + L].max() for s in starts])
            return obs, float((1 + np.sum(c >= obs)) / (1 + len(c))), int(len(c)), float(np.percentile(c, 99))

        obs, p, nc, p99 = rank(stack)
        i = t0 + int(np.argmax(stack[t0:t1]))
        w = dict(stack_observed=round(obs, 2), p_empirical=round(p, 4), n_control=nc, control_p99=round(p99, 2),
                 max_possible=round(scan.CLIP * len(z), 1), best_origin_utc=str(seis.EPOCH + dt.timedelta(seconds=i)),
                 stations={})
        for k, (s, half) in per.items():
            o, pk, _, _ = rank(s)
            j = t0 + int(np.argmax(s[t0:t1]))
            w["stations"][k] = dict(z_max=round(o, 2), p_empirical=round(pk, 4), tolerance_s=half,
                                    arrival_utc=str(seis.EPOCH + dt.timedelta(seconds=j + info[k]["travel_s"])),
                                    implied_origin_utc=str(seis.EPOCH + dt.timedelta(seconds=j)))
        out["windows"][wname] = w
    return out


def amplitude(tag, ev, k, arrival):
    """2-8 Hz RMS ground velocity (nm/s) in the 10 s around an arrival, and in the 5 min before it."""
    from obspy import UTCDateTime, read
    import sensitivity
    net, sta, loc, cha = ev["stations"][k][:4]
    t = UTCDateTime(arrival)
    st = read(str(seis.HERE / "data" / f"calib_{tag}" / f"{net}.{sta}.{loc.replace('-', '')}.{cha}.{t.strftime('%Y%m%d')}.mseed"))
    st.merge(fill_value=0)
    tr = st[0]
    tr.trim(t - 420, t + 300)
    tr.detrend("demean")
    tr.filter("bandpass", freqmin=2, freqmax=8, corners=4, zerophase=True)
    g, _ = sensitivity.gain(net, sta, loc, cha, str(t - 3600)[:19], str(t + 3600)[:19])
    sig = tr.slice(t - 5, t + 5).data / g * 1e9
    noi = tr.slice(t - 330, t - 30).data / g * 1e9
    return dict(signal_rms_nm_s=round(float(np.sqrt(np.mean(sig ** 2))), 1), noise_rms_nm_s=round(float(np.sqrt(np.mean(noi ** 2))), 1),
                peak_nm_s=round(float(np.abs(tr.slice(t - 15, t + 15).data).max() / g * 1e9), 1)), tr


def figure(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ev = EVENTS["SANJUAN"]
    w = res["SANJUAN"]["windows"]["ctbto_1351_pm90s"]["stations"]
    names = [k for k in ("SHEL", "ASCN", "TRIS", "HOPE", "EFI") if k in w]
    fig, ax = plt.subplots(len(names), 1, figsize=(12, 1.9 * len(names)))
    for a, k in zip(ax, names):
        d = res["SANJUAN"]["stations"][k]
        pred = dt.datetime(2017, 11, 15, 13, 51) + dt.timedelta(seconds=d["travel_s"])
        amp, tr = amplitude("SANJUAN", ev, k, pred)
        a.plot(tr.times() - 420, tr.data, lw=0.4, color="k")
        a.axvspan(-90, 90, color="orange", alpha=0.25)
        a.set_ylabel(f"{k}\n{d['dist_km']} km", fontsize=8)
        a.set_xlim(-400, 290)
    ax[0].set_title("ARA San Juan event, 15 Nov 2017: 2-8 Hz vertical, seconds from the T arrival predicted for 13:51:00 UTC "
                    "at 1.48 km/s (orange: +-90 s)", fontsize=9)
    fig.tight_layout()
    fig.savefig(seis.HERE / "figs" / "sanjuan.png", dpi=110)


def main():
    res = {tag: run(tag, ev) for tag, ev in EVENTS.items()}
    for k, s in res["SANJUAN"]["windows"]["ctbto_1351_pm90s"]["stations"].items():
        if s["z_max"] >= 4:
            # the stack reads a max-filtered series; find the burst itself inside the tolerance window
            zz = np.load(seis.HERE / "data" / "calib_SANJUAN" / f"z_{k}.npy")
            j = int((dt.datetime.fromisoformat(s["arrival_utc"]) - seis.EPOCH).total_seconds())
            h = s["tolerance_s"]
            jj = j + int(np.nanargmax(zz[j:j + 2 * h + 1]))
            s["burst_peak_utc"] = str(seis.EPOCH + dt.timedelta(seconds=jj))
            s["z_raw"] = round(float(zz[jj]), 1)
            s["origin_implied_by_burst_utc"] = str(seis.EPOCH + dt.timedelta(seconds=jj - res["SANJUAN"]["stations"][k]["travel_s"]))
            s["bursts_this_large_in_3_days"] = int(len([1 for a_, b_, m_ in __import__("kaam").bursts(zz, min(s["z_raw"], 8.0))]))
            s["amplitude"] = amplitude("SANJUAN", EVENTS["SANJUAN"], k, s["burst_peak_utc"])[0]
    figure(res)
    (seis.HERE / "results" / "calib.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
