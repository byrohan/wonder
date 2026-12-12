"""Positive controls: do catalogued earthquakes show up at the predicted times?

For every USGS-catalogued earthquake of 5-11 March 2014 in and around the Indian
Ocean, predict the ocean-borne (T-phase, 1.48 km/s) and the first body-wave (P)
arrival at each station and read the largest envelope z-score in the same
tolerance window that scan.py uses. A random-time baseline gives the false rate.

    python controls.py        # writes results/controls.csv and results/controls_summary.json
"""
import csv
import io
import json
import ssl
import urllib.request

import numpy as np
from obspy.taup import TauPyModel

import scan
import seis

URL = ("https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=2014-03-05"
       "&endtime=2014-03-11T22:00:00&minlatitude=-65&maxlatitude=20&minlongitude=35"
       "&maxlongitude=125&minmagnitude=4&orderby=time-asc")
Z_DET = 4.0


def catalogue():
    cache = seis.DATA / "usgs_events.csv"
    if not cache.exists():
        try:
            import certifi
            ctx = ssl.create_default_context(cafile=certifi.where())
        except ImportError:
            ctx = ssl.create_default_context()
        req = urllib.request.Request(URL, headers={"User-Agent": "wonder-mh370-seismic/1.0"})
        cache.write_bytes(urllib.request.urlopen(req, timeout=120, context=ctx).read())
    return list(csv.DictReader(io.StringIO(cache.read_text())))


def peak(z, t, half):
    a, b = int(t - half), int(t + half + 1)
    if a < 0 or b > len(z):
        return np.nan
    w = z[a:b]
    return float(np.nanmax(w)) if np.isfinite(w).mean() > 0.5 else np.nan


def main():
    z = scan.load_z()
    model = TauPyModel("iasp91")
    rows = []
    for ev in catalogue():
        t0 = seis.sec(*map(int, (ev["time"][:4], ev["time"][5:7], ev["time"][8:10],
                                  ev["time"][11:13], ev["time"][14:16])), float(ev["time"][17:23].rstrip("Z")))
        la, lo, dep, mag = float(ev["latitude"]), float(ev["longitude"]), float(ev["depth"]), float(ev["mag"])
        for k in z:
            sla, slo = scan.coords(k)
            d = seis.dist_km(la, lo, sla, slo)
            tt_t = d / scan.C_T
            arr = model.get_travel_times(max(dep, 0.0), d / 111.195, ["P", "Pdiff", "PKP", "PKIKP"])
            tt_p = arr[0].time if arr else np.nan
            rows.append(dict(time=ev["time"], lat=la, lon=lo, depth_km=dep, mag=mag, place=ev["place"],
                             station=k, dist_km=round(d, 1),
                             z_T=round(peak(z[k], t0 + tt_t, scan.tol_of(tt_t)), 2),
                             z_P=round(peak(z[k], t0 + tt_p, 15), 2) if np.isfinite(tt_p) else np.nan))
    scan.RES.mkdir(exist_ok=True)
    with open(scan.RES / "controls.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    # random-time baseline with the same windows
    rng = np.random.default_rng(370)
    summ = {"z_detect": Z_DET, "n_events": len({r["time"] for r in rows}), "stations": {}}
    for k in z:
        mine = [r for r in rows if r["station"] == k]
        zt = np.array([r["z_T"] for r in mine])
        zp = np.array([r["z_P"] for r in mine])
        mags = np.array([r["mag"] for r in mine])
        dist = np.array([r["dist_km"] for r in mine])
        base = np.array([peak(z[k], t, 30) for t in rng.integers(4000, seis.NSEC - 4000, 4000)])
        base = base[np.isfinite(base)]
        ent = {"baseline_frac_z_ge_det": round(float((base >= Z_DET).mean()), 4)}
        for name, sel in (("all", np.isfinite(zt)), ("M>=5", (mags >= 5) & np.isfinite(zt)),
                          ("M<5 & <3000km", (mags < 5) & (dist < 3000) & np.isfinite(zt))):
            if sel.sum():
                ent[name] = dict(n=int(sel.sum()), T_detected=int((zt[sel] >= Z_DET).sum()),
                                 P_detected=int((zp[sel] >= Z_DET).sum()))
        summ["stations"][k] = ent
    (scan.RES / "controls_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
