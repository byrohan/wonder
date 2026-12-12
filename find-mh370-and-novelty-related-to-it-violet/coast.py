"""Coastal seismometers in south-west Australia as stand-ins for the Perth Canyon hydrophones.

The two IMOS loggers off Perth Canyon were between recordings from 00:40:10 to 00:44:36 UTC on 8 March 2014,
which is when sound from 33-35 S on the 7th arc would have reached them (imos.py alt). Seismometers on the
coast behind them recorded without gaps. Ocean sound (a T phase) that reaches the continental slope carries
on inland as ground motion, weakly. This script asks how weakly, with a yardstick both kinds of instrument
recorded: the T phase of the Mw 5.1 Carlsberg Ridge earthquake of 7 March 2014 (41 dB above background at
Perth Canyon at 5-15 Hz, peak about 08:51:49 UTC), and then looks at the gap.

    python coast.py        # ~40 MB of miniSEED from EarthScope into data/coast/ -> results/coast.json

Public data: Australian National Seismograph Network (AU), Australian Seismometers in Schools (S1) and
IU.NWAO, all through EarthScope FDSN web services.
"""
import datetime as dt
import json
import pathlib
import ssl
import urllib.request

import certifi
import numpy as np
from obspy import read

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data" / "coast"
CTX = ssl.create_default_context(cafile=certifi.where())

# net, sta, loc, cha, lat, lon  (stations within about 250 km of the coast between Carnarvon and Albany)
STATIONS = [("S1", "AUBUS", "--", "HHZ", -33.6601, 115.3828), ("S1", "AUALB", "--", "HHZ", -34.9995, 117.9046),
            ("S1", "AUMAZ", "--", "HHZ", -32.0069, 116.0384), ("AU", "RKGY", "--", "SHZ", -34.6094, 116.9773),
            ("AU", "MTKN", "00", "SHZ", -31.9333, 115.7737), ("AU", "CARL", "00", "SHZ", -31.9835, 115.9267),
            ("AU", "MUN", "--", "BHZ", -31.9783, 116.2120), ("IU", "NWAO", "10", "BHZ", -32.9277, 117.2390),
            ("AU", "KLBR", "--", "SHZ", -31.5915, 117.7546), ("AU", "MORW", "--", "BHZ", -29.0679, 116.0403),
            ("AU", "BLDU", "--", "BHZ", -30.6147, 116.7091)]
WINDOWS = {"mw51": (dt.datetime(2014, 3, 7, 8, 25), dt.datetime(2014, 3, 7, 9, 15)),
           "night": (dt.datetime(2014, 3, 8, 0, 15), dt.datetime(2014, 3, 8, 1, 55))}
BAND = (2.0, 8.0)


def fetch(net, sta, loc, cha, t0, t1):
    DATA.mkdir(parents=True, exist_ok=True)
    f = DATA / f"{net}.{sta}.{cha}.{t0:%Y%m%dT%H%M}.mseed"
    if not f.exists():
        url = (f"https://service.earthscope.org/fdsnws/dataselect/1/query?net={net}&sta={sta}&loc={loc}&cha={cha}"
               f"&starttime={t0:%Y-%m-%dT%H:%M:%S}&endtime={t1:%Y-%m-%dT%H:%M:%S}")
        try:
            raw = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "wonder-mh370-seismic/1.0"}),
                                         timeout=300, context=CTX).read()
        except Exception as e:                      # 204 no data, or a network error
            print("no data", net, sta, cha, t0, e)
            raw = b""
        f.write_bytes(raw)
    return f if f.stat().st_size > 0 else None


def series(f):
    """Start time, 2-8 Hz power in 1 s bins, the same smoothed over 10 s, and a robust z of the smoothed log power."""
    st = read(str(f))
    gaps = len(st.get_gaps())
    st.merge(fill_value=0)
    tr = st[0]
    tr.detrend("demean")
    tr.filter("bandpass", freqmin=BAND[0], freqmax=BAND[1], corners=4, zerophase=True)
    fs = int(round(tr.stats.sampling_rate))
    n = len(tr.data) // fs
    p = (tr.data[:n * fs].astype(float) ** 2).reshape(n, fs).mean(axis=1)
    sm = np.convolve(p, np.ones(10) / 10, mode="same")
    lg = np.log10(sm + 1e-30)
    med = np.median(lg)
    mad = 1.4826 * np.median(np.abs(lg - med))
    return tr.stats.starttime.datetime, p, sm, (lg - med) / mad, float(mad), gaps


def peak(s, sm, z, a, b):
    i0, i1 = int((a - s).total_seconds()), int((b - s).total_seconds())
    k = i0 + int(np.argmax(sm[i0:i1]))
    return dict(utc=str(s + dt.timedelta(seconds=k))[11:19], z=round(float(z[k]), 1),
                dB_over_median=round(10 * float(np.log10(sm[k] / np.median(sm))), 1))


def main():
    out = {}
    for net, sta, loc, cha, la, lo in STATIONS:
        row = dict(lat=la, lon=lo, channel=cha)
        f = fetch(net, sta, loc, cha, *WINDOWS["mw51"])
        if f:
            s, p, sm, z, mad, gaps = series(f)
            row["mw51_T_phase"] = peak(s, sm, z, dt.datetime(2014, 3, 7, 8, 49), dt.datetime(2014, 3, 7, 8, 58))
            row["mw51_window_gaps"] = gaps
            row["z6_level_dB_over_median"] = round(60 * mad, 1)
        g = fetch(net, sta, loc, cha, *WINDOWS["night"])
        if g:
            s, p, sm, z, mad, gaps = series(g)
            row["night_gaps"] = gaps
            row["night_z6_level_dB_over_median"] = round(60 * mad, 1)
            row["signal_0134"] = peak(s, sm, z, dt.datetime(2014, 3, 8, 1, 32, 30), dt.datetime(2014, 3, 8, 1, 38))
            row["perth_canyon_gap_0039_0049"] = peak(s, sm, z, dt.datetime(2014, 3, 8, 0, 39), dt.datetime(2014, 3, 8, 0, 49))
            row["seconds_above_z6_in_night"] = int((z >= 6).sum())
        out[f"{net}.{sta}"] = row
        print(f"{net}.{sta}", json.dumps({k: v for k, v in row.items() if k not in ("lat", "lon")}))
    (HERE / "results" / "coast.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
