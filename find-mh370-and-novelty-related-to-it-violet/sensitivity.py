"""What the 7th-arc null does and does not rule out, in physical units.

For each station: ambient 2-8 Hz ground-velocity noise during 00:15-01:05 UTC on
8 March 2014 (instrument gain from the FDSN station service), and the size of a
10 s arrival that would have reached the z-scores needed for the three-station
stack to rank in the top 1 % of control windows.

    python sensitivity.py     # writes results/sensitivity.json
"""
import json
import ssl
import urllib.request

import numpy as np

import scan
import seis

STATION_WS = {"GE": "https://geofon.gfz-potsdam.de/fdsnws/station/1/query"}
DEFAULT_WS = "https://service.earthscope.org/fdsnws/station/1/query"
NAMES = ["AIS", "COCO", "XMIS", "XMI", "DGAR", "RER", "PAF", "KAAM"]


def gain(net, sta, loc, cha, t0="2014-03-08T00:00:00", t1="2014-03-08T02:00:00"):
    """Counts per (m/s) from the channel-level text response."""
    try:
        import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        ctx = ssl.create_default_context()
    url = (f"{STATION_WS.get(net, DEFAULT_WS)}?net={net}&sta={sta}&loc={loc}&cha={cha}&level=channel"
           f"&format=text&starttime={t0}&endtime={t1}")
    req = urllib.request.Request(url, headers={"User-Agent": "wonder-mh370-seismic/1.0"})
    txt = urllib.request.urlopen(req, timeout=60, context=ctx).read().decode()
    row = [l for l in txt.splitlines() if l and not l.startswith("#")][0].split("|")
    return float(row[11]), row[13]


def main():
    a, b = int(seis.sec(2014, 3, 8, 0, 15)), int(seis.sec(2014, 3, 8, 1, 5))
    summ = json.loads((scan.RES / "scan_summary.json").read_text())
    tier = summ["sets"]["near3"]["A_impact_within_150s"]
    p99, med = tier["control_p99"], tier["control_median"]
    z_all3 = p99 / 3
    z_two = (p99 - med / 3) / 2
    out = {"window_utc": "2014-03-08 00:15-01:05", "band_hz": [2, 8],
           "stack_top1pct_threshold": p99,
           "z_needed_if_equal_at_all_three": round(z_all3, 2),
           "z_needed_at_two_with_third_typical": round(z_two, 2), "stations": {}}
    for k in NAMES:
        net, sta, loc, cha = scan.STATIONS[k][:4]
        p = seis.band_power(net, sta, loc, cha)
        ps = seis.nan_boxcar(p, 10)[a:b]
        lg = np.log10(ps[np.isfinite(ps)])
        mad = float(np.median(np.abs(lg - np.median(lg))))
        g, units = gain(net, sta, loc, cha)
        rms_counts = float(np.sqrt(np.nanmedian(ps)))
        noise = rms_counts / g * 1e9      # nm/s
        ent = {"gain_counts_per_m_s": g, "gain_units": units, "noise_rms_nm_s": round(noise, 2),
               "mad_log10_power": round(mad, 4)}
        for name, zz in (("all_three", z_all3), ("two_stations", z_two), ("z5", 5.0)):
            ratio = 10 ** (zz * 1.4826 * mad)
            ent[f"arrival_rms_nm_s_for_{name}"] = round(noise * np.sqrt(max(ratio - 1, 0)), 2)
            ent[f"arrival_over_noise_for_{name}"] = round(float(np.sqrt(max(ratio - 1, 0))), 2)
        out["stations"][k] = ent
        print(k, ent)
    (scan.RES / "sensitivity.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
