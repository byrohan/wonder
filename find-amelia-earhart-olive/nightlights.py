#!/usr/bin/env python3
"""The search ship at night.

A ship working an underwater vehicle round the clock carries deck lights.  The VIIRS day-night band on three
satellites (Suomi NPP, NOAA-20, NOAA-21) passes over Howland within about fifty minutes of each other near
01:30 local time every night, and NASA serves the pictures as plain images (GIBS, no login).  The lights of a
33 m vessel are at the limit of these pictures, so no blind search is made.  The test is at the places where
ships.py found a vessel by day: on each night, is there a point of light within 2.3 km there in at least two of
the three satellites, brighter than at about 600 other places within 50 nm on the same night?

    python3 nightlights.py fetch     # one image a night per satellite, 24 August to 20 December 2023 and
                                     # 25 September to 15 November 2024; kept in data/dnb/ (about 0.5 GB)
    python3 nightlights.py           # out/nightlights.json, out/nightlights.csv, out/nightlights.png (run ships.py first)

The images are 8-bit pictures of the radiance, not the radiance itself, so brightness here is in units of the
local scatter of the dark sea.  Imagery from NASA's Global Imagery Browse Services (GIBS), part of NASA's Earth
Science Data and Information System (ESDIS).
"""
import csv
import io
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
D = os.path.join(H, "data", "dnb")
RES = 1.0 / 240                                   # degrees a pixel, about 460 m
BB = (-2.0, -179.99, 4.0, -174.5)                 # south, west, north, east
LAYERS = {"SNPP": "VIIRS_SNPP_DayNightBand_At_Sensor_Radiance", "NOAA20": "VIIRS_NOAA20_DayNightBand", "NOAA21": "VIIRS_NOAA21_DayNightBand"}
SPANS = (("2023-08-24", "2023-12-20"), ("2024-09-25", "2024-11-15"))
HOWLAND = (0.8067, -176.6167)


def days(a, b):
    return [str(d) for d in np.arange(np.datetime64(a), np.datetime64(b) + np.timedelta64(1, "D"))]


def fetch_one(job):
    import requests
    from PIL import Image
    sat, day = job
    fn = os.path.join(D, "%s_%s.npy" % (sat, day))
    if os.path.exists(fn):
        return True
    w, h = int(round((BB[3] - BB[1]) / RES)), int(round((BB[2] - BB[0]) / RES))
    url = ("https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=%s&STYLES=&CRS=EPSG:4326"
           "&BBOX=%g,%g,%g,%g&WIDTH=%d&HEIGHT=%d&FORMAT=image/png&TIME=%s") % (LAYERS[sat], BB[0], BB[1], BB[2], BB[3], w, h, day)
    try:
        r = requests.get(url, headers={"User-Agent": "research-script/1.0"}, timeout=180)
        if r.status_code != 200 or not r.headers.get("content-type", "").startswith("image"):
            return False
        a = np.array(Image.open(io.BytesIO(r.content)).convert("RGB")).astype(np.float32).mean(-1)
        np.save(fn, np.round(a).astype(np.uint8))
        return True
    except Exception:
        return False


def fetch():
    os.makedirs(D, exist_ok=True)
    jobs = [(s, d) for a, b in SPANS for d in days(a, b) for s in LAYERS]
    with ThreadPoolExecutor(3) as ex:
        ok = list(ex.map(fetch_one, jobs))
    print(len(jobs), "images wanted,", sum(ok), "in hand")


def zmap(g):
    """Brightness above the surrounding sea in units of its local scatter, after a 3-pixel mean (a point light
    is about three pixels across at this sampling)."""
    from scipy import ndimage as ndi
    g = ndi.uniform_filter(g.astype(np.float32), size=3)
    up = lambda x: np.kron(x, np.ones((3, 3), np.float32))[:g.shape[0], :g.shape[1]]
    d = g - up(ndi.median_filter(g[::3, ::3], size=11))
    return d / (1.48 * up(ndi.median_filter(np.abs(d[::3, ::3]), size=21)) + 0.3)


def at(zs, lat, lon, k=5):
    """Each satellite's brightest point within 5 pixels (2.3 km) of a place."""
    i, j = int((BB[2] - lat) / RES), int((lon - BB[1]) / RES)
    return [float(z[i - k:i + k + 1, j - k:j + k + 1].max()) for z in zs]


def two(v):
    """The second-highest of the satellites' values: two must agree."""
    return sorted(v)[-2] if len(v) >= 2 else -9.0


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    V = json.load(open(os.path.join(O, "ships.json")))["vessels"]
    rng = np.random.default_rng(3)
    rows, out = [], dict(places=[], nights_tested=0)
    for v in V:
        day0 = np.datetime64(v["when"][:10])
        ctrl = [(v["lat"] + rng.uniform(-0.8, 0.8), v["lon"] + rng.uniform(-0.8, 0.8)) for _ in range(650)]
        ctrl = [c for c in ctrl if all(np.hypot(c[0] - w["lat"], c[1] - w["lon"]) > 0.08 for w in V)]
        mine = []
        for day in days(str(day0 - np.timedelta64(17, "D")), str(day0 + np.timedelta64(23, "D"))):
            zs, names = [], []
            for s in LAYERS:
                fn = os.path.join(D, "%s_%s.npy" % (s, day))
                if os.path.exists(fn):
                    g = np.load(fn)
                    if g.max() > 0:
                        zs.append(zmap(g))
                        names.append(s)
            if len(zs) < 2:
                continue
            c = np.array([two(at(zs, la, lo)) for la, lo in ctrl])
            val = at(zs, v["lat"], v["lon"])
            p = float((1 + (c >= two(val)).sum()) / (1 + len(c)))
            wider = {}                       # the same test with a wider window, since a vessel moves between day and night
            for k, name in ((8, "p_within_3.7_km"), (11, "p_within_5_km")):
                ck = np.array([two(at(zs, la, lo, k)) for la, lo in ctrl])
                wider[name] = round(float((1 + (ck >= two(at(zs, v["lat"], v["lon"], k))).sum()) / (1 + len(ck))), 4)
            mine.append(dict(place="%.4fN %.4fW" % (v["lat"], -v["lon"]), seen_by_day=v["when"][:10], night=day,
                             days_from_the_day_sighting=int((np.datetime64(day) - day0) / np.timedelta64(1, "D")),
                             satellites="+".join(names), brightness=" ".join("%.1f" % x for x in val), second_highest=round(two(val), 1),
                             control_places=len(c), p=round(p, 4), **wider))
        rows += mine
        hits = [m for m in mine if min(m["p"], m["p_within_3.7_km"], m["p_within_5_km"]) <= 0.005]
        out["places"].append(dict(place=mine[0]["place"], seen_by_day=v["when"][:10], nights_tested=len(mine),
                                  nights_with_a_light=[dict(night=m["night"], brightness=m["brightness"], satellites=m["satellites"], p=m["p"],
                                                            p_within_3_7_km=m["p_within_3.7_km"], p_within_5_km=m["p_within_5_km"]) for m in hits],
                                  expected_by_chance=round(0.005 * len(mine), 2)))
    # the six nights from the first day sighting of November 2023 to the second, at the first place, taken together
    from scipy.stats import chi2
    six = [r for r in rows if r["seen_by_day"] == "2023-11-14" and 0 <= r["days_from_the_day_sighting"] <= 5]
    if six:
        out["six_nights_14_to_19_november_2023_at_the_first_place"] = dict(
            p_each=[r["p"] for r in six], fisher_p=round(float(chi2.sf(-2 * sum(np.log(r["p"]) for r in six), 2 * len(six))), 4))
    out["nights_tested"] = len(rows)
    out["lights_at_p_0.005"] = {k: sum(r[k] <= 0.005 for r in rows) for k in ("p", "p_within_3.7_km", "p_within_5_km")}
    out["expected_by_chance_each"] = round(0.005 * len(rows), 2)
    out["note"] = ("night images are labelled by Greenwich date; the pass is near 13:30 GMT, 01:30 at Howland, so the night labelled with the "
                   "day of a Sentinel-2 sighting (22:15 GMT) falls nine hours before it")
    json.dump(out, open(os.path.join(O, "nightlights.json"), "w"), indent=1)
    with open(os.path.join(O, "nightlights.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(out, indent=1))
    fig, axs = plt.subplots(len(V), 1, figsize=(11, 2.6 * len(V)), squeeze=False)
    for ax, v in zip(axs[:, 0], V):
        m = [r for r in rows if r["seen_by_day"] == v["when"][:10] and r["place"] == "%.4fN %.4fW" % (v["lat"], -v["lon"])]
        x = [r["days_from_the_day_sighting"] for r in m]
        ax.bar(x, [-np.log10(r["p"]) for r in m], color=["tab:red" if r["p"] <= 0.005 else "0.6" for r in m])
        ax.axhline(-np.log10(0.005), color="k", lw=0.6, ls=":")
        ax.axvline(0.37, color="tab:blue", lw=1)
        ax.set_ylabel("-log10 p")
        ax.set_title("A light by night at %.3fN %.3fW (seen by day %s, blue line)" % (v["lat"], -v["lon"], v["when"][:10]), fontsize=9)
    axs[-1, 0].set_xlabel("nights from the daytime sighting")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "nightlights.png"), dpi=90)


if __name__ == "__main__":
    fetch() if len(sys.argv) > 1 and sys.argv[1] == "fetch" else main()
