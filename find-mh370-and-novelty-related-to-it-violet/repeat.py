"""A catalogued earthquake 60 km from the official fix as an empirical travel-time reference.

The ISC Bulletin lists an ML 4.6 earthquake on 2013-03-17 18:43:35 UTC at 2.494 N
68.925 E: 60 km from the official fix of the 01:34:50 HA01 signal (2.11 N 69.31 E)
and on the same bearing from HA01 (301.5 deg against 301.6). The IDC picked its T
phase at HA01. If the 2014 signal came from the same spot, the delay between the
Maldives station KAAM and HA01 must be the same for both, whatever the sound speed.

    python repeat.py        # -> results/repeat.json, figs/repeat.png
    python repeat.py mnc    # the same test at Minicoy -> results/repeat_mnc.json
"""
import datetime as dt
import json
import pathlib
import urllib.request

import numpy as np
from obspy import UTCDateTime, read

import bulletin
import kaam
import seis

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data" / "repeat"
KAAM = (0.49264, 72.99486)
T_HA01_2014 = dt.datetime(2014, 3, 8, 1, 34, 50)
EVENTS = {   # origin, lat, lon, ISC event id
    "2013-03-17 ML 4.6 (60 km from the fix)": (dt.datetime(2013, 3, 17, 18, 43, 35), 2.4942, 68.9253, "606940441"),
    "2014-03-07 Mw 5.1 (271 km from the fix)": (dt.datetime(2014, 3, 7, 7, 40, 39), 2.3131, 66.8818, "604093674"),
}


def fetch(t0, t1):
    DATA.mkdir(parents=True, exist_ok=True)
    f = DATA / f"GE.KAAM.BHZ.{t0:%Y%m%dT%H%M}.mseed"
    if not f.exists():
        url = ("https://geofon.gfz-potsdam.de/fdsnws/dataselect/1/query?net=GE&sta=KAAM&cha=BHZ"
               f"&starttime={t0:%Y-%m-%dT%H:%M:%S}&endtime={t1:%Y-%m-%dT%H:%M:%S}")
        f.write_bytes(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "wonder-mh370-seismic/1.0"}),
                                             timeout=300, context=bulletin_ctx()).read())
    return f


def bulletin_ctx():
    import ssl
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def zseries(t0, t1):
    """2-8 Hz power in 1 s bins, 10 s boxcar, robust z over the whole window (same recipe as seis.py)."""
    st = read(str(fetch(t0, t1)))
    st.merge(fill_value=0)
    tr = st[0]
    tr.detrend("demean")
    tr.filter("bandpass", freqmin=2, freqmax=8, corners=4, zerophase=True)
    fs = int(round(tr.stats.sampling_rate))
    n = len(tr.data) // fs
    p = (tr.data[:n * fs].astype(float) ** 2).reshape(n, fs).mean(axis=1)
    p = np.convolve(p, np.ones(10) / 10, mode="same")
    lp = np.log10(p + 1e-30)
    med = np.median(lp)
    z = (lp - med) / (1.4826 * np.median(np.abs(lp - med)))
    POWER[tr.stats.starttime.datetime] = p
    return tr.stats.starttime.datetime, z


POWER = {}
FIX = (2.11, 69.31)


def excess_power(start, when):
    """Smoothed 2-8 Hz power at a time, less the window's median (counts squared)."""
    p = POWER[start]
    return float(p[int((when - start).total_seconds())] - np.median(p))


def t_phase(start, z, a, b, thr=4.0):
    """Peak inside [a, b] and the run of z >= thr around it."""
    i0, i1 = int((a - start).total_seconds()), int((b - start).total_seconds())
    k = i0 + int(np.argmax(z[i0:i1]))
    lo = hi = k
    while lo > 0 and z[lo - 1] >= thr:
        lo -= 1
    while hi < len(z) - 1 and z[hi + 1] >= thr:
        hi += 1
    at = lambda i: start + dt.timedelta(seconds=int(i))
    return dict(onset=at(lo), peak=at(k), end=at(hi), z=round(float(z[k]), 1), seconds_above=int(hi - lo + 1))


def ha01_time(event_id, origin, lat, lon):
    """Mean of the IDC T picks at H01W1-3 for this event (ISF bulletin from the ISC)."""
    pk = bulletin.event_picks(dict(event=event_id, origin=origin, lat=lat, lon=lon))
    ts = []
    for p in pk:
        h, m, s = p["time"].split(":")
        t = origin.replace(hour=int(h), minute=int(m), second=0, microsecond=0) + dt.timedelta(seconds=float(s))
        ts.append(t + dt.timedelta(days=1) if t < origin else t)
    mean = min(ts) + sum(((t - min(ts)) for t in ts), dt.timedelta()) / len(ts)
    return mean, pk[0]["azimuth"], len(pk)


def main():
    out = {}
    s14, z14 = zseries(dt.datetime(2014, 3, 7, 23, 30), dt.datetime(2014, 3, 8, 1, 30))
    obs = t_phase(s14, z14, dt.datetime(2014, 3, 8, 0, 29, 30), dt.datetime(2014, 3, 8, 0, 31, 0))
    out["kaam_burst_2014"] = {k: str(v) if isinstance(v, dt.datetime) else v for k, v in obs.items()}
    for name, (origin, la, lo, eid) in EVENTS.items():
        d = seis.dist_km(la, lo, *KAAM)
        s, z = zseries(origin - dt.timedelta(minutes=30), origin + dt.timedelta(minutes=45))
        tp = t_phase(s, z, origin + dt.timedelta(seconds=d / 1.52 - 15), origin + dt.timedelta(seconds=d / 1.45 + 60))
        p = t_phase(s, z, origin + dt.timedelta(seconds=d / 8.3 - 10), origin + dt.timedelta(seconds=d / 7.0 + 20))
        tha, az, n = ha01_time(eid, origin, la, lo)
        g = kaam.G.Inverse(kaam.HA01[0], kaam.HA01[1], la, lo)
        row = dict(origin_utc=str(origin), lat=la, lon=lo, kaam_dist_km=round(d), ha01_dist_km=round(g["s12"] / 1000),
                   ha01_geometric_bearing=round(g["azi1"] % 360, 2), ha01_measured_azimuth=az, ha01_T_pick_utc=str(tha), ha01_hydrophones=n,
                   kaam_P={k: str(v) if isinstance(v, dt.datetime) else v for k, v in p.items()},
                   kaam_T={k: str(v) if isinstance(v, dt.datetime) else v for k, v in tp.items()},
                   kaam_T_apparent_speed_onset_km_s=round(d / (tp["onset"] - origin).total_seconds(), 4))
        for key in ("onset", "peak"):
            delay = (tha - tp[key]).total_seconds()
            pred = T_HA01_2014 - dt.timedelta(seconds=delay)
            row[f"ha01_minus_kaam_{key}_s"] = round(delay, 1)
            row[f"predicted_kaam_{key}_2014_utc"] = str(pred)
            row[f"observed_minus_predicted_{key}_s"] = round((obs[key] - pred).total_seconds(), 1)
        # how big would the 2014 source be, if it were the same kind of event at the official fix?
        ratio = excess_power(s, tp["peak"]) / excess_power(s14, obs["peak"])
        ratio_r = ratio * d / seis.dist_km(FIX[0], FIX[1], *KAAM)          # cylindrical spreading to the fix's distance from KAAM
        mag = float(name.split()[2])
        row["kaam_T_peak_power_over_2014_burst"] = round(ratio, 1)
        row["same_after_range_correction"] = round(ratio_r, 1)
        row["magnitude_of_2014_source_if_T_energy_scales_with_moment"] = round(mag - (2 / 3) * float(np.log10(ratio_r)), 1)
        row["magnitude_of_2014_source_if_T_amplitude_scales_with_magnitude"] = round(mag - 0.5 * float(np.log10(ratio_r)), 1)
        out[name] = row
        out.setdefault("_series", {})[name] = (s, z, tp, origin)
    series = out.pop("_series")
    (HERE / "results" / "repeat.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(11, 6.5))
    for a, (name, (s, z, tp, origin)) in zip(ax, series.items()):
        k = int((tp["peak"] - s).total_seconds())
        a.plot(np.arange(-150, 200), z[k - 150:k + 200], color="k", lw=0.9)
        a.set_title(f"KAAM, T phase of {name}: z of 2-8 Hz power, seconds from its peak ({tp['peak']:%H:%M:%S} UTC)", fontsize=9)
    k = int((obs["peak"] - s14).total_seconds())
    ax[2].plot(np.arange(-150, 200), z14[k - 150:k + 200], color="C3", lw=0.9)
    ax[2].set_title(f"KAAM, the 8 March 2014 burst: seconds from its peak ({obs['peak']:%H:%M:%S} UTC)", fontsize=9)
    fig.tight_layout()
    fig.savefig(HERE / "figs" / "repeat.png", dpi=110)


MNC = (8.281517, 73.059799)


def mnc_power(t0, t1):
    """Minicoy (IN.MNC, 100 Hz, EarthScope): 2-8 Hz power in 1 s bins and its 10 s boxcar."""
    DATA.mkdir(parents=True, exist_ok=True)
    f = DATA / f"IN.MNC.HHZ.{t0:%Y%m%dT%H%M}.mseed"
    if not f.exists():
        url = ("https://service.earthscope.org/fdsnws/dataselect/1/query?net=IN&sta=MNC&loc=--&cha=HHZ"
               f"&starttime={t0:%Y-%m-%dT%H:%M:%S}&endtime={t1:%Y-%m-%dT%H:%M:%S}")
        f.write_bytes(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "wonder-mh370-seismic/1.0"}),
                                             timeout=300, context=bulletin_ctx()).read())
    st = read(str(f))
    gaps = st.get_gaps()
    st.merge(fill_value=0)
    tr = st[0]
    tr.detrend("demean")
    tr.filter("bandpass", freqmin=2, freqmax=8, corners=4, zerophase=True)
    fs = int(round(tr.stats.sampling_rate))
    n = len(tr.data) // fs
    p = (tr.data[:n * fs].astype(float) ** 2).reshape(n, fs).mean(axis=1)
    return tr.stats.starttime.datetime, p, np.convolve(p, np.ones(10) / 10, mode="same"), len(gaps)


def mnc():
    """The same empirical clock at Minicoy, which (unlike KAAM) is sensitive to range along the bearing."""
    origin, la, lo, eid = EVENTS["2013-03-17 ML 4.6 (60 km from the fix)"]
    d = seis.dist_km(la, lo, *MNC)
    s, p, sm, gaps = mnc_power(origin - dt.timedelta(minutes=20), origin + dt.timedelta(minutes=30))
    at = lambda start, i: start + dt.timedelta(seconds=int(i))
    lp = np.log10(sm + 1e-30)
    z = (lp - np.median(lp)) / (1.4826 * np.median(np.abs(lp - np.median(lp))))
    i0, i1 = int((origin - s).total_seconds() + d / 1.52 - 15), int((origin - s).total_seconds() + d / 1.45 + 60)
    k = i0 + int(np.argmax(sm[i0:i1]))
    tha, az, n = ha01_time(eid, origin, la, lo)
    delay = (tha - at(s, k)).total_seconds()
    pred = T_HA01_2014 - dt.timedelta(seconds=delay)
    out = {"reference_2013": dict(mnc_dist_km=round(d), gaps=gaps, T_peak_utc=str(at(s, k)), T_peak_z=round(float(z[k]), 1),
                                  T_peak_apparent_speed_km_s=round(d / (at(s, k) - origin).total_seconds(), 4),
                                  ha01_minus_mnc_peak_s=round(delay, 1)),
           "predicted_mnc_peak_2014_utc": str(pred)}
    s2, p2, sm2, gaps2 = mnc_power(dt.datetime(2014, 3, 8, 0, 0), dt.datetime(2014, 3, 8, 1, 10))
    lp2 = np.log10(sm2 + 1e-30)
    med2, mad2 = np.median(lp2), 1.4826 * np.median(np.abs(lp2 - np.median(lp2)))
    z2 = (lp2 - med2) / mad2
    j = int((pred - s2).total_seconds())
    out["observed_2014"] = dict(gaps=gaps2, max_z_within_30s=round(float(z2[j - 30:j + 31].max()), 1),
                                max_z_within_120s=round(float(z2[j - 120:j + 121].max()), 1),
                                time_of_max_within_120s=str(at(s2, j - 120 + int(np.argmax(z2[j - 120:j + 121])))),
                                fraction_of_hour_with_z_above_that_in_30s=round(float((z2 >= z2[j - 30:j + 31].max()).mean()), 3))
    out["mnc_bursts_from_minicoy_py_minus_predicted_s"] = {t: round((dt.datetime.fromisoformat("2014-03-08T" + t) - pred).total_seconds())
                                                          for t in ("00:25:39", "00:28:22", "00:36:05")}
    # how big should it be? scale the 2013 T phase down by the factor measured at KAAM for the same two events
    rep = json.loads((HERE / "results" / "repeat.json").read_text())
    rk = next(v for k_, v in rep.items() if k_.startswith("2013-03-17"))["kaam_T_peak_power_over_2014_burst"]
    ex = float(sm[k] - np.median(p)) / rk
    out["expected_size_2014"] = dict(kaam_power_ratio_2013_quake_over_burst=rk,
                                     expected_z_at_mnc=round(float((np.log10(np.median(sm2) + ex) - med2) / mad2), 1),
                                     expected_excess_over_median_noise=round(ex / float(np.median(sm2)), 2))
    (HERE / "results" / "repeat_mnc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    import sys
    mnc() if sys.argv[1:] == ["mnc"] else main()
