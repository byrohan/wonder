"""Debris drift from real buoy tracks: which part of the 7th arc sends floating objects to where and when
the aircraft pieces were actually found?

Data: NOAA Global Drifter Program, 6-hourly quality-controlled positions of every surface drifter that was ever
in the Indian Ocean (lat 50S-12N, lon 18E-126E), from the public AOML ERDDAP server (table drifter_6hour_qc).
Method (the Markov-chain idea of Miron et al. 2019, rebuilt here): the ocean is cut into 1-degree cells; every
pair of positions of one drifter 5 days apart is one observed move from cell to cell; the table of those moves
is used to carry a cloud of probability forward in 5-day steps from each part of the arc.  For each piece of
debris the chance of having reached the cells around its beach by the day it was found is read off.
Also: the real drifters that happened to be near the arc in March 2014, and where they went.
Output: results/drift.json, figs/drift.png
"""
import json
import sys
from pathlib import Path

import numpy as np

import paths
import sat

HERE = Path(__file__).resolve().parent
RAW = HERE / "data" / "gdp" / "indian.csv"
NPZ = HERE / "data" / "gdp" / "indian.npz"
LAT0, LAT1, LON0, LON1 = -50, 12, 18, 126
NLAT, NLON = LAT1 - LAT0, LON1 - LON0
STEP_D = 5
DAY0 = np.datetime64("2014-03-08T00:00")

# piece, where found (lat, lon), date found.  Dates and places as in the Malaysian/ATSB debris summaries.
DEBRIS = [
    ("flaperon, Reunion", -20.92, 55.65, "2015-07-29"),
    ("flap track fairing, Xai-Xai, Mozambique", -25.10, 33.75, "2015-12-27"),
    ("stabiliser panel, Vilankulo, Mozambique", -22.00, 35.40, "2016-02-27"),
    ("engine cowling, Mossel Bay, South Africa", -34.15, 22.15, "2016-03-22"),
    ("cabin panel, Rodrigues", -19.70, 63.42, "2016-03-30"),
    ("outboard flap, Ile Bernache, Mauritius", -20.00, 57.75, "2016-05-10"),
    ("outboard flap, Pemba, Tanzania", -5.10, 39.85, "2016-06-20"),
]


def load():
    if not NPZ.exists():
        import pandas as pd
        df = pd.read_csv(RAW, skiprows=[1], usecols=[0, 1, 2, 3, 4], names=["id", "time", "lat", "lon", "dl"], header=0,
                         dtype={"id": "int64", "lat": "float32", "lon": "float32"}, on_bad_lines="skip")
        df = df.dropna(subset=["lat", "lon", "time"])
        t = pd.to_datetime(df["time"], utc=True, errors="coerce")
        dl = pd.to_datetime(df["dl"], utc=True, errors="coerce")
        ok = t.notna()
        hours = ((t[ok] - pd.Timestamp("1979-01-01", tz="UTC")) / pd.Timedelta(hours=1)).astype("int64").values
        dlh = ((dl[ok] - pd.Timestamp("1979-01-01", tz="UTC")) / pd.Timedelta(hours=1)).fillna(-1e9).astype("int64").values
        np.savez_compressed(NPZ, id=df["id"].values[ok.values], h=hours, lat=df["lat"].values[ok.values], lon=df["lon"].values[ok.values], dl=dlh)
    z = np.load(NPZ)
    return z["id"], z["h"], z["lat"], z["lon"], z["dl"]


def cell(lat, lon):
    i = np.clip(np.floor(lat - LAT0).astype(int), 0, NLAT - 1)
    j = np.clip(np.floor(lon - LON0).astype(int), 0, NLON - 1)
    return i * NLON + j


def transition(ids, h, lat, lon, dl, undrogued_only=True):
    """Row-normalised table of 5-day moves between cells (dense, about 6,700 x 6,700)."""
    order = np.lexsort((h, ids))
    ids, h, lat, lon, dl = ids[order], h[order], lat[order], lon[order], dl[order]
    und = (dl > 0) & (h >= dl)                       # drogue recorded as lost and the fix is after that date
    key = ids.astype(np.int64) * 10_000_000 + h      # unique per drifter and hour
    want = key + STEP_D * 24
    pos = np.searchsorted(key, want)
    pos[pos >= len(key)] = len(key) - 1
    found = key[pos] == want
    sel = found & (h % 24 == 0)
    if undrogued_only:
        sel &= und
    c0, c1 = cell(lat[sel], lon[sel]), cell(lat[pos[sel]], lon[pos[sel]])
    n = NLAT * NLON
    P = np.zeros((n, n), dtype=np.float32)
    np.add.at(P, (c0, c1), 1.0)
    cnt = P.sum(axis=1)
    has = cnt > 0
    P[has] /= cnt[has, None]
    P[~has, ~has] = 0.0
    idx = np.where(~has)[0]
    P[idx, idx] = 1.0                                # cells never visited: stay put (land, or no data)
    return P, cnt, int(sel.sum()), int(und.sum())


def first_passage(P, starts, target, n_steps):
    """Probability of having entered the target cells within n_steps, for each start distribution (rows of starts)."""
    Q = P.copy()
    Q[target] = 0.0
    X = starts.copy()
    got = np.zeros((n_steps + 1, len(starts)), dtype=np.float64)
    acc = X[:, target].sum(axis=1)
    X[:, target] = 0.0
    got[0] = acc
    for k in range(1, n_steps + 1):
        X = X @ Q
        acc = acc + X[:, target].sum(axis=1)
        X[:, target] = 0.0
        got[k] = acc
    return got


def main():
    ids, h, lat, lon, dl = load()
    print(f"{len(ids):,} drifter positions, {len(np.unique(ids)):,} drifters")
    t7 = sat.hms("00:19:29.416")
    arc_lat = np.arange(-40.0, -7.9, 1.0)
    arc_lon = paths.arc_lon_v(t7, 18400.0, arc_lat, 0.0)
    n = NLAT * NLON
    clat = (np.arange(n) // NLON) + LAT0 + 0.5
    clon = (np.arange(n) % NLON) + LON0 + 0.5
    out = {"arc_lat": arc_lat.tolist(), "arc_lon": [float(x) for x in arc_lon], "debris": [d[0] for d in DEBRIS], "variants": {}}
    for variant, und_only in (("undrogued", True), ("all drifters", False)):
        P, cnt, npairs, nund = transition(ids, h, lat, lon, dl, und_only)
        seen = cnt > 0
        starts = np.zeros((len(arc_lat), n), dtype=np.float32)
        for k, (la, lo) in enumerate(zip(arc_lat, arc_lon)):
            near = seen & (np.abs(clat - la) <= 1.0) & (np.abs(clon - lo) <= 1.0)
            starts[k, near] = 1.0 / max(near.sum(), 1)
        rec = {"pairs": npairs, "cells_with_data": int(seen.sum()), "items": {}}
        logl = np.zeros(len(arc_lat))
        for name, la, lo, date in DEBRIS:
            days = int((np.datetime64(date) - DAY0) / np.timedelta64(1, "D"))
            target = np.where(seen & (np.hypot(clat - la, (clon - lo) * np.cos(np.radians(la))) <= 1.5))[0]
            got = first_passage(P, starts, target, days // STEP_D)
            p = got[-1]
            rec["items"][name] = {"days": days, "target_cells": int(len(target)), "p_reached_by_find_date": [float(x) for x in p]}
            logl += np.log(np.maximum(p, 1e-12))
        # Western Australia: cells within 1.5 degrees of the coast between Cape Leeuwin and North West Cape
        wa = np.where(seen & (clon >= 112.5) & (clon <= 116.0) & (clat >= -35.5) & (clat <= -21.5))[0]
        got_wa = first_passage(P, starts, wa, 800 // STEP_D)
        rec["p_reach_west_australia_by_day_800"] = [float(x) for x in got_wa[-1]]
        # every beach where pieces turned up (the seven above plus Madagascar's east coast), taken together
        wio = np.zeros(n, bool)
        for name, la, lo, date in DEBRIS:
            wio |= seen & (np.hypot(clat - la, (clon - lo) * np.cos(np.radians(la))) <= 1.5)
        wio |= seen & (clon >= 47.0) & (clon <= 51.5) & (clat >= -26.0) & (clat <= -12.0)
        got_wio = first_passage(P, starts, np.where(wio)[0], 800 // STEP_D)
        rec["p_reach_any_find_area_by_day_800"] = [float(x) for x in got_wio[-1]]
        rec["ratio_west_australia_to_find_areas"] = [float(a / max(b, 1e-9)) for a, b in zip(got_wa[-1], got_wio[-1])]
        fl = np.where(seen & (np.hypot(clat - DEBRIS[0][1], (clon - DEBRIS[0][2]) * np.cos(np.radians(DEBRIS[0][1]))) <= 1.5))[0]
        got_fl = first_passage(P, starts, fl, 508 // STEP_D)
        rec["flaperon_reunion_p_by_day_300_400_508"] = [[float(got_fl[300 // STEP_D][k]), float(got_fl[400 // STEP_D][k]), float(got_fl[-1][k])] for k in range(len(arc_lat))]
        gm = np.exp(logl / len(DEBRIS))
        rec["geometric_mean_p"] = [float(x) for x in gm]
        like = np.exp(logl - logl.max())
        rec["joint_likelihood_rel"] = [float(x) for x in like]
        out["variants"][variant] = rec
        print(f"\n{variant}: {npairs:,} five-day moves, {int(seen.sum())} cells with data")
        print(" arc lat | " + " | ".join(f"{d[0].split(',')[1].strip()[:9]:>9}" for d in DEBRIS) + " | W.Austr. | joint (rel.)")
        for k in range(len(arc_lat)):
            if int(arc_lat[k]) % 2 == 0:
                print(f" {arc_lat[k]:7.0f} | " + " | ".join(f"{rec['items'][d[0]]['p_reached_by_find_date'][k]:9.3f}" for d in DEBRIS)
                      + f" | {got_wa[-1][k]:8.3f} | {like[k]:8.3f} | any find area {got_wio[-1][k]:.3f}, Australia:finds {got_wa[-1][k] / max(got_wio[-1][k], 1e-9):5.2f}, per-item mean {gm[k]:.3f}, Reunion by day 300/400/508 {got_fl[60][k]:.3f}/{got_fl[80][k]:.3f}/{got_fl[-1][k]:.3f}")
    # the real drifters near the arc in March 2014
    hh0 = int((DAY0 - np.datetime64("1979-01-01T00:00")) / np.timedelta64(1, "h"))
    win = (np.abs(h - hh0) <= 24 * 10)
    al = np.arange(-41.0, -17.9, 0.1)
    ao = paths.arc_lon_v(t7, 18400.0, al, 0.0)
    analog = []
    for d in np.unique(ids[win]):
        m = (ids == d)
        hd, la, lo = h[m], lat[m], lon[m]
        o = np.argsort(hd); hd, la, lo = hd[o], la[o], lo[o]
        k0 = int(np.argmin(np.abs(hd - hh0)))
        dist = np.hypot((al - la[k0]) * 111.2, (ao - lo[k0]) * 111.2 * np.cos(np.radians(la[k0])))
        if dist.min() > 400 or la[k0] < -42 or la[k0] > -18:
            continue
        und = bool(dl[m][o][k0] > 0 and hd[k0] >= dl[m][o][k0])
        later = {}
        for dd in (200, 508, 700):
            kk = np.where(hd == hh0 + dd * 24)[0]
            later[str(dd)] = [float(la[kk[0]]), float(lo[kk[0]])] if len(kk) else None
        last_d = float((hd[-1] - hh0) / 24.0)
        analog.append({"id": int(d), "lat": float(la[k0]), "lon": float(lo[k0]), "km_from_arc": float(dist.min()), "undrogued": und,
                       "later": later, "last_day_in_box": last_d, "last_pos": [float(la[-1]), float(lo[-1])]})
    analog.sort(key=lambda r: r["lat"])
    out["drifters_near_arc_march_2014"] = analog
    print("\nreal drifters within 400 km of the arc on 8 March 2014 (day 0) and where they were later:")
    for r in analog:
        f = lambda p: "      -      " if p is None else f"{p[0]:6.1f} {p[1]:6.1f}"
        print(f"  {r['id']:>9} at {r['lat']:6.1f} {r['lon']:6.1f} ({r['km_from_arc']:3.0f} km from arc, {'no drogue' if r['undrogued'] else 'drogued  '}) | day 200: {f(r['later']['200'])} | day 508: {f(r['later']['508'])} | last seen day {r['last_day_in_box']:5.0f} at {r['last_pos'][0]:6.1f} {r['last_pos'][1]:6.1f}")
    (HERE / "results" / "drift.json").write_text(json.dumps(out))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    v = out["variants"]["undrogued"]
    for name in out["debris"]:
        ax[0].plot(arc_lat, v["items"][name]["p_reached_by_find_date"], label=name.split(",")[1].strip() + " (" + name.split(",")[0] + ")")
    ax[0].plot(arc_lat, v["p_reach_west_australia_by_day_800"], "k--", label="Western Australia by day 800")
    ax[0].set_xlabel("start latitude on the 7th arc"); ax[0].set_ylabel("chance of reaching the beach by the find date"); ax[0].legend(fontsize=6, frameon=False)
    for name, vv in out["variants"].items():
        ax[1].plot(arc_lat, vv["joint_likelihood_rel"], label=name)
    ax[1].set_xlabel("start latitude on the 7th arc"); ax[1].set_ylabel("joint likelihood of all seven finds (relative)"); ax[1].legend(frameon=False)
    fig.tight_layout(); fig.savefig(HERE / "figs" / "drift.png", dpi=130)


if __name__ == "__main__":
    main()
