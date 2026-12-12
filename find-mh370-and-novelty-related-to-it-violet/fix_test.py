"""Is there seismic support for the official source of the 01:34:50 UTC HA01 signal?

Curtin CMST (Duncan, McCauley, Gavrilov, 4 Sep 2014; ATSB final report 2017, App. I)
fitted the HA01 bearing and the HA01, Rottnest and Scott Reef arrival times to a source
at 2.11 N 69.31 E, 00:25:13 UTC (sd 0.67 deg, 0.96 deg, 85 s), "near the Carlsberg Ridge"
and "likely of geological origin". That inference was not tested against seismometers.

Here: for the four nearest open broadband stations plus La Reunion, read the largest
envelope z-score in the window where P, S or the ocean-borne T phase from that source
would arrive (window = 2 sd of origin time and position), in two bands, and rank it
against every equal-length window of the same station during 5-11 March 2014.

Sensitivity is measured, not assumed: the same reading is taken for every ISC-listed
earthquake of that week in the central and northern Indian Ocean.

    python fix_test.py      # writes results/fix_test.json, results/regional_controls.csv
"""
import csv
import io
import json
import ssl
import urllib.request

import numpy as np
from geographiclib.geodesic import Geodesic
from obspy.taup import TauPyModel

import scan
import seis

G = Geodesic.WGS84
MODEL = TauPyModel("iasp91")
FIX = dict(lat=2.11, lon=69.31, t0=seis.sec(2014, 3, 8, 0, 25, 13.3), sd_t=85.0, sd_km=110.0)
STN = ["KAAM", "DGAR", "MSEY", "PALK", "RER"]
SPEED = {"P": 8.1, "S": 4.6, "T": scan.C_T}
BANDS = [(1.0, 4.0), (2.0, 8.0)]
ISC = ("http://www.isc.ac.uk/fdsnws/event/1/query?starttime=2014-03-05T00:00:00"
       "&endtime=2014-03-11T22:00:00&minlatitude=-35&maxlatitude=20&minlongitude=45"
       "&maxlongitude=92&format=text")


def arrivals(lat, lon, depth=10.0):
    out = {}
    for k in STN:
        la, lo = scan.coords(k)
        d = G.Inverse(lat, lon, la, lo)["s12"] / 1000.0
        deg = d / 111.195
        p = MODEL.get_travel_times(depth, deg, ["P", "p", "Pn"])
        s = MODEL.get_travel_times(depth, deg, ["S", "s", "Sn"])
        out[k] = dict(dist_km=d, P=p[0].time if p else np.nan, S=s[0].time if s else np.nan, T=d / scan.C_T)
    return out


def window_rank(z, t, half):
    """Max z in [t-half, t+half] and its rank among all equal-length windows of the week."""
    a, b = int(t - half), int(t + half + 1)
    w = z[a:b]
    if np.isfinite(w).mean() < 0.5:
        return None
    obs = float(np.nanmax(w))
    L = b - a
    starts = np.arange(a % L, seis.NSEC - L, L)
    starts = starts[(starts + L <= a) | (starts >= b)]
    ctrl = np.array([np.nanmax(z[s:s + L]) if np.isfinite(z[s:s + L]).mean() > 0.5 else np.nan for s in starts])
    ctrl = ctrl[np.isfinite(ctrl)]
    return dict(z_max=round(obs, 2), at_utc=seis.hms(a + int(np.nanargmax(w))), half_window_s=int(half),
                p_empirical=round(float((1 + np.sum(ctrl >= obs)) / (1 + len(ctrl))), 3), n_control=int(len(ctrl)))


def isc_events():
    cache = seis.DATA / "isc_week_indian.txt"
    if not cache.exists():
        req = urllib.request.Request(ISC, headers={"User-Agent": "wonder-mh370-seismic/1.0"})
        cache.write_bytes(urllib.request.urlopen(req, timeout=180).read())
    rows = []
    for line in cache.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("|")
        try:
            t = f[1]
            mag = float(f[10]) if f[10] else np.nan
            rows.append(dict(time=t, lat=float(f[2]), lon=float(f[3]), depth=float(f[4] or 10), mag=mag,
                             author=f[11], place=f[12]))
        except (ValueError, IndexError):
            continue
    return rows


def main():
    scan.RES.mkdir(exist_ok=True)
    zs = {b: scan.load_z(b) for b in BANDS}
    out = {"fix": {"lat": FIX["lat"], "lon": FIX["lon"], "origin_utc": "2014-03-08T00:25:13.3",
                   "sd_time_s": FIX["sd_t"], "sd_position_km": FIX["sd_km"]}, "stations": {}}
    arr = arrivals(FIX["lat"], FIX["lon"])
    pvals = []
    for k in STN:
        ent = {"dist_km": round(arr[k]["dist_km"])}
        for ph in ("P", "S", "T"):
            half = 2 * FIX["sd_t"] + 2 * FIX["sd_km"] / SPEED[ph] + 10
            for b in BANDS:
                r = window_rank(zs[b][k], FIX["t0"] + arr[k][ph], half)
                if r:
                    r["predicted_utc"] = seis.hms(FIX["t0"] + arr[k][ph])
                    ent[f"{ph}_{b[0]:g}-{b[1]:g}Hz"] = r
                    pvals.append(r["p_empirical"])
        out["stations"][k] = ent
        print(k, json.dumps(ent))
    out["n_tests"] = len(pvals)
    out["min_p"] = min(pvals)
    out["n_p_below_0.05"] = int(sum(p < 0.05 for p in pvals))
    out["expected_below_0.05_by_chance"] = round(0.05 * len(pvals), 2)

    # measured sensitivity: ISC-listed events of the same week, same reading
    rows = []
    for ev in isc_events():
        t0 = seis.sec(*map(int, (ev["time"][:4], ev["time"][5:7], ev["time"][8:10], ev["time"][11:13],
                                  ev["time"][14:16])), float(ev["time"][17:]))
        a = arrivals(ev["lat"], ev["lon"], min(max(ev["depth"], 0.0), 600.0))
        for k in STN:
            row = dict(time=ev["time"], lat=ev["lat"], lon=ev["lon"], mag=ev["mag"], author=ev["author"],
                       place=ev["place"], station=k, dist_km=round(a[k]["dist_km"]))
            for ph, half in (("P", 20), ("S", 25), ("T", 45)):
                best = np.nan
                if np.isfinite(a[k][ph]):
                    for b in BANDS:
                        i = int(t0 + a[k][ph])
                        w = zs[b][k][max(i - half, 0):i + half + 1]
                        if len(w) and np.isfinite(w).mean() > 0.5:
                            best = np.nanmax([best, np.nanmax(w)])
                row[f"z_{ph}"] = round(float(best), 2) if np.isfinite(best) else ""
            rows.append(row)
    with open(scan.RES / "regional_controls.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    # detection table: any phase z>=5 (false rate measured from random times with same windows)
    rng = np.random.default_rng(370)
    fa = {}
    for k in STN:
        hits = 0
        ts = rng.integers(5000, seis.NSEC - 5000, 2000)
        for t in ts:
            m = max(np.nanmax(np.nan_to_num(zs[b][k][t - 45:t + 46], nan=-9)) for b in BANDS)
            hits += m >= 5
        fa[k] = round(hits / len(ts), 3)
    table = []
    for lo, hi in ((0, 3.5), (3.5, 4.0), (4.0, 4.5), (4.5, 9)):
        for dlo, dhi in ((0, 1500), (1500, 3000), (3000, 9000)):
            sel = [r for r in rows if np.isfinite(r["mag"]) and lo <= r["mag"] < hi and dlo <= r["dist_km"] < dhi]
            if not sel:
                continue
            det = sum(1 for r in sel if max([x for x in (r["z_P"], r["z_S"], r["z_T"]) if x != ""] or [0]) >= 5)
            table.append(dict(mag=f"{lo}-{hi}", dist_km=f"{dlo}-{dhi}", pairs=len(sel), detected_z_ge_5=det))
    out["regional_controls"] = {"n_events": len({r["time"] for r in rows}), "false_rate_any_phase_z_ge_5": fa,
                                "detection_table": table}
    (scan.RES / "fix_test.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out["regional_controls"], indent=1))
    print("tests", out["n_tests"], "min p", out["min_p"], "n<0.05", out["n_p_below_0.05"])


if __name__ == "__main__":
    main()
