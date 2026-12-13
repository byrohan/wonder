#!/usr/bin/env python3
"""Looking for the search ships from orbit.

The sonar search of late 2023 near Howland (Deep Sea Vision; about 5,200 square statute miles by its own account)
has published no footprint.  Its ship is reported as a 110-foot vessel.  Sentinel-2 photographs a band of sea
round Howland and Baker every five days at 10 m, and a vessel is steel on a dark sea.  This script reads the
passes, finds small, sharp, lone bright objects on open water, and keeps the ones that are solid in four bands
at once, which sun glint and most cloud puffs are not.

Passes read: every pass there is over the nine tiles (2019, then June 2022 on).  Three seasons are set apart:
the search (25 August 2023 to 10 January 2024), the same months a year earlier as a control, and the autumn
of 2024 when the firm went back.

    python3 ships.py scan       # 20 m near-infrared of each pass, read over HTTP; data/ships/cand.json (resumes)
    python3 ships.py chips      # 10 m chips (four bands, 640 m square) of what the scan kept; data/ships/chips.npz
    python3 ships.py            # out/ships.json, out/ships.csv, out/ships.png, out/ships_chips.png
    python3 ships.py control    # the same steps on the Tarawa anchorage, where vessels lie; out/ships_control.json
    python3 ships.py plant      # the found vessel's own signature planted in every pass of its season; then run
                                # `python3 ships.py` again to add the map of where it would have been kept

Nothing is kept on disk but the candidate list and the chips.  The bands come from the public Sentinel-2 archive
on AWS through Element84's Earth Search.  Contains modified Copernicus Sentinel data.
"""
import json
import os
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
D = os.path.join(H, "data", "ships")
ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="2")
BBOX = [-177.9, -0.8, -175.3, 1.7]
WINDOW = "2019-01-01/2026-12-12"
SEASONS = (("2022-08-25", "2023-01-10"), ("2023-08-25", "2024-01-10"), ("2024-08-25", "2024-12-20"))   # control, search, return
CONTROL, SEARCH, RETURN = SEASONS
MIDDLE = ("1NDA", "1NEA", "1NFA")
HOWLAND, BAKER = (0.8067, -176.6167), (0.1936, -176.4769)
TARAWA = (172.905, 1.368, 172.985, 1.42)       # the anchorage in the lagoon north of Betio
THR = 300.0                                     # near-infrared counts above the surrounding sea at 20 m (0.03 in reflectance)


def items(bbox=BBOX, window=WINDOW):
    from pystac_client import Client
    c = Client.open("https://earth-search.aws.element84.com/v1")
    return list(c.search(collections=["sentinel-2-l2a"], bbox=bbox, datetime=window, max_items=30000).items())


def wanted(it):
    """Every pass.  (The first census, commit 172236e, read the three middle tiles for every date and the outer
    six for the three seasons only; set SHIPS_FIRST_CENSUS=1 to repeat that.)"""
    if not os.environ.get("SHIPS_FIRST_CENSUS"):
        return True
    day, tile = it.properties["datetime"][:10], it.id.split("_")[1]
    return tile in MIDDLE or any(a <= day <= b for a, b in SEASONS)


def detect(a, thr=THR):
    """Small bright objects in a 20 m near-infrared tile: brighter than the sea round them by `thr` and by eight
    times its local scatter, at most 200 m long."""
    from scipy import ndimage as ndi
    v = a.astype(np.float32)
    nod = a == 0
    up = lambda x: np.kron(x, np.ones((5, 5), np.float32))[:v.shape[0], :v.shape[1]]
    bg = up(ndi.median_filter(v[::5, ::5], size=11))
    d = v - bg
    d[nod] = 0
    mad = up(ndi.median_filter(np.abs(d[::5, ::5]), size=11))
    lab, n = ndi.label(d > np.maximum(thr, 8 * 1.48 * mad), structure=np.ones((3, 3)))
    out = []
    if n == 0:
        return out
    for k, s in enumerate(ndi.find_objects(lab), 1):
        h, w = s[0].stop - s[0].start, s[1].stop - s[1].start
        if max(h, w) > 10:
            continue
        m = lab[s] == k
        rr, cc = np.nonzero(m)
        wts = d[s][m]
        r, c = s[0].start + float((rr * wts).sum() / wts.sum()), s[1].start + float((cc * wts).sum() / wts.sum())
        if r < 90 or c < 90 or r > v.shape[0] - 90 or c > v.shape[1] - 90:
            continue
        if nod[int(r) - 80:int(r) + 80:8, int(c) - 80:int(c) + 80:8].any():
            continue
        ri, ci = int(round(r)), int(round(c))
        ring = (d[ri - 12:ri + 13, ci - 12:ci + 13].sum() - d[ri - 5:ri + 6, ci - 5:ci + 6].sum()) / (625 - 121)
        out.append(dict(r=round(r, 1), c=round(c, 1), npx=int(m.sum()), peak=round(float(wts.max())), length=int(max(h, w)),
                        n150=int((d[ri - 7:ri + 8, ci - 7:ci + 8] > 150).sum()), ring=round(float(ring))))
    return out


def lone20(x):
    """A vessel of 25 to 45 m at 20 m is under a pixel of steel: one to six pixels over the threshold, a sharp edge
    (few pixels even 0.015 brighter than the sea within 150 m) and dark water in the ring 100 to 250 m out."""
    return x["peak"] >= 330 and x["npx"] <= 6 and x["n150"] <= 8 and x["ring"] <= 20


def large20(x):
    """A vessel of 55 to 75 m at 20 m, from those at anchor off Tarawa on 12 October 2023."""
    return x["peak"] >= 900 and x["npx"] <= 16 and x["length"] <= 6 and x["n150"] <= 28 and x["ring"] <= 40


def scan_one(it, cap=150):
    import rasterio
    try:
        with rasterio.Env(**ENV):
            with rasterio.open(it.assets["nir08"].href) as ds:
                a = ds.read(1)
                tr, crs = ds.transform, ds.crs.to_epsg()
        det = [x for x in detect(a) if lone20(x) or large20(x)]
        n = len(det)
        det = sorted(det, key=lambda x: -x["peak"])[:cap]
        for x in det:
            x["e"], x["n"] = round(tr.c + x["c"] * 20 + 10), round(tr.f - x["r"] * 20 - 10)
        return dict(id=it.id, when=it.properties["datetime"][:19], cloud=round(it.properties.get("eo:cloud_cover", -1), 1),
                    sun_az=it.properties.get("view:sun_azimuth"), clear_sea=round(float(((a > 0) & (a < 600)).mean()), 3),
                    epsg=crs, kept_at_20m=n, href=it.assets["nir08"].href, cand=det)
    except Exception as e:
        return dict(id=it.id, error=str(e)[:120])


def scan(its=None, name="cand"):
    os.makedirs(D, exist_ok=True)
    p = os.path.join(D, name + ".json")
    done = [r for r in json.load(open(p)) if "cand" in r] if os.path.exists(p) else []
    its = [i for i in items() if wanted(i)] if its is None else its
    have = set(r["id"] for r in done)
    todo = [i for i in its if i.id not in have]
    t = time.time()
    with ThreadPoolExecutor(6) as ex:
        res = done + list(ex.map(scan_one, todo))
    json.dump(res, open(p, "w"))
    ok = [r for r in res if "cand" in r]
    print(len(its), "passes wanted,", len(todo), "read now,", len(ok), "in hand,", sum(len(r["cand"]) for r in ok), "candidates kept,", round(time.time() - t), "s")
    return res


def chip_one(job, half=32):
    import rasterio
    from rasterio.windows import Window
    href, e, n = job
    base = href.rsplit("/", 1)[0] + "/"
    out = []
    try:
        with rasterio.Env(**ENV):
            for b in ("B02", "B03", "B04", "B08"):
                with rasterio.open(base + b + ".tif") as ds:
                    c, r = int((e - ds.transform.c) / 10), int((ds.transform.f - n) / 10)
                    out.append(ds.read(1, window=Window(c - half, r - half, 2 * half, 2 * half), boundless=True))
        return np.stack(out)
    except Exception:
        return None


def chips(res=None, name="chips"):
    res = json.load(open(os.path.join(D, "cand.json"))) if res is None else res
    jobs, meta = [], []
    for r in res:
        for x in r.get("cand", []):
            jobs.append((r["href"], x["e"], x["n"]))
            meta.append(dict(id=r["id"], when=r["when"], sun_az=r["sun_az"], cloud=r["cloud"], epsg=r["epsg"], kept_at_20m=r["kept_at_20m"], **x))
    p = os.path.join(D, name + ".npz")
    old = {}
    if os.path.exists(p):                    # chips already in hand are not fetched again
        z = np.load(p)
        old = {(m["id"], m["e"], m["n"]): c for m, c in zip(json.loads(str(z["meta"])), z["chips"])}
    t = time.time()
    todo = [i for i, m in enumerate(meta) if (m["id"], m["e"], m["n"]) not in old]
    with ThreadPoolExecutor(16) as ex:
        new = dict(zip(todo, ex.map(chip_one, [jobs[i] for i in todo])))
    got = [new[i] if i in new else old[(m["id"], m["e"], m["n"])] for i, m in enumerate(meta)]
    keep = [i for i, g in enumerate(got) if g is not None and g.shape == (4, 64, 64)]
    np.savez_compressed(p, chips=np.stack([got[i] for i in keep]).astype(np.uint16),
                        meta=json.dumps([meta[i] for i in keep]))
    print(len(jobs), "chips wanted,", len(todo), "fetched now,", len(keep), "in hand,", round(time.time() - t), "s")


def measure(ch, sun_az):
    """Size, colour, solidity and shadow of the object at the middle of a 10 m chip (blue, green, red, near-infrared)."""
    from scipy import ndimage as ndi
    nir = ch[3].astype(np.float32)
    bg = np.median(nir)
    sd = 1.48 * np.median(np.abs(nir - bg)) + 1.0
    d = nir - bg
    core = d[24:40, 24:40]
    pk = float(core.max())
    lab, _ = ndi.label(d > max(0.35 * pk, 6 * sd))
    r0, c0 = np.unravel_index(np.argmax(core), core.shape)
    k = lab[24 + r0, 24 + c0]
    m = lab == k
    rr, cc = np.nonzero(m)
    w = np.clip(d[m], 1.0, None)
    major = minor = 12.0
    head = 0.0
    if len(rr) >= 3 and k > 0:
        ev, evec = np.linalg.eigh(np.cov(np.vstack([cc, rr]), aweights=w))
        major, minor = 2.355 * np.sqrt(max(ev[1], 0.08)) * 10, 2.355 * np.sqrt(max(ev[0], 0.08)) * 10
        head = float(np.degrees(np.arctan2(evec[0, 1], -evec[1, 1])) % 180)
    cy, cx = 24 + r0, 24 + c0
    # solid: the four bands are taken a fraction of a second to two seconds apart from slightly different angles, so a
    # thing on the sea surface that stays put has the same shape in all four; sun glint and anything aloft do not
    box = [ch[b].astype(np.float32)[cy - 5:cy + 6, cx - 5:cx + 6] - np.median(ch[b]) for b in range(4)]
    cor = np.corrcoef([b.ravel() for b in box])
    # a shadow: the darkest 3x3 mean along the line away from the sun, against the same in eleven other directions
    vis = ch.astype(np.float32).sum(0)
    sm = ndi.uniform_filter(vis - np.median(vis), size=3)
    mins = []
    for da in range(0, 360, 30):
        a2 = np.radians((sun_az or 0) + 180 + da)
        dist = np.arange(4, 30)
        rs = np.clip(np.round(cy - dist * np.cos(a2)).astype(int), 0, 63)
        cs = np.clip(np.round(cx + dist * np.sin(a2)).astype(int), 0, 63)
        mins.append(float(sm[rs, cs].min()))
    oth = np.array(mins[1:])
    shadow = (np.median(oth) - mins[0]) / (1.48 * np.median(np.abs(oth - np.median(oth))) + 1.0)
    col = [float(ch[b].astype(np.float32)[m].mean() - np.median(ch[b])) if k > 0 else 0.0 for b in range(4)]
    # open water: outside the middle 160 m, the share of the 640 m square more than 0.01 off the sea's own brightness
    out = np.ones(nir.shape, bool)
    out[24:40, 24:40] = False
    rough = float((np.abs(d[out]) > 100).mean())
    # compact: a 35 m hull blurred by the camera lights a dozen 10 m pixels at most; a puff of cloud lights more
    lit = int((d[20:44, 20:44] > max(0.15 * pk, 150.0)).sum())
    return dict(peak10=round(pk), major_m=round(float(major)), minor_m=round(float(minor)), heading=round(head), pixels=int(m.sum()) if k > 0 else 0,
                blue=round(col[0]), green=round(col[1]), red=round(col[2]), nir=round(col[3]),
                solid=round(float(np.nanmin(cor[np.triu_indices(4, 1)])), 2), shadow=round(float(shadow), 1), rough=round(rough, 3), lit=lit)


def vessel10(f):
    """Solid (lowest correlation between any two bands 0.88 or more), not foam (as bright in the near-infrared as in
    the visible), no cloud's shadow beside it, and of a vessel's size."""
    if f["solid"] < 0.88 or f["nir"] < 0.8 * f["red"] or f["nir"] < 0.75 * f["blue"] or f["blue"] < 150 or f["shadow"] > 4:
        return None
    if f["peak10"] >= 1400 and 40 <= f["major_m"] <= 120 and f["minor_m"] <= 28:
        return "55 m or more"
    if f["peak10"] >= 800 and 3 <= f["pixels"] <= 22 and f["major_m"] <= 50 and f["minor_m"] <= 20:
        return "25 to 45 m"
    return None


_T = {}


def lonlat(epsg, e, n):
    from pyproj import Transformer
    if epsg not in _T:
        _T[epsg] = Transformer.from_crs("EPSG:%d" % epsg, "EPSG:4326", always_xy=True)
    return _T[epsg].transform(e, n)


def sightings(name="chips", land=(HOWLAND, BAKER)):
    z = np.load(os.path.join(D, name + ".npz"))
    meta = json.loads(str(z["meta"]))
    rows, seen = [], set()
    for ch, m in zip(z["chips"], meta):
        f = measure(ch, m["sun_az"])
        kind = vessel10(f)
        if kind is None:
            continue
        lon, lat = lonlat(m["epsg"], m["e"], m["n"])
        if land and min(np.hypot((lat - a) * 111, (lon - b) * 111) for a, b in land) < 3:
            continue
        key = (m["when"][:10], round(lat, 2), round(lon, 2))
        if key in seen:                      # the same object in the overlap of two tiles
            continue
        seen.add(key)
        # a puff of cloud is solid too, but sits in a field of cloud and shadow, or is wider than a hull; a pass with
        # hundreds of lone bright objects is glint or noise.  A vessel here is a compact solid object on open water in
        # a quiet pass.
        setting = "cloud field" if f["rough"] > 0.1 else "glint or noise" if m["kept_at_20m"] > 100 else \
            "diffuse" if f["lit"] > (14 if kind == "25 to 45 m" else 40) else "open water"
        rows.append(dict(when=m["when"], tile=m["id"].split("_")[1], lat=round(float(lat), 4), lon=round(float(lon), 4), kind=kind, setting=setting,
                         e=m["e"], n=m["n"], peak20=m["peak"], others_kept_in_that_pass=m["kept_at_20m"] - 1, cloud_pct=m["cloud"], chip=ch, **f))
    return sorted(rows, key=lambda r: r["when"])


def control():
    """End to end on water where vessels are known to lie: every pass over the Tarawa anchorage in the search season."""
    os.makedirs(D, exist_ok=True)
    its = [i for i in items([172.93, 1.36, 172.97, 1.40], "%s/%s" % SEARCH) if "NQB" in i.id]
    res = scan(its, "tarawa_cand")
    chips(res, "tarawa_chips")
    rows = [r for r in sightings("tarawa_chips", land=None) if TARAWA[0] < r["lon"] < TARAWA[2] and TARAWA[1] < r["lat"] < TARAWA[3]]
    per = {}
    for r in rows:                           # lagoon water is not open sea, so the setting is not asked of these
        per.setdefault(r["when"][:10], []).append(r["kind"])
    passes = [dict(when=x["when"][:10], cloud_pct=x["cloud"], vessels_found=len(per.get(x["when"][:10], [])),
                   of_which_25_to_45_m=per.get(x["when"][:10], []).count("25 to 45 m")) for x in sorted(res, key=lambda x: x.get("when", "")) if "when" in x]
    small = [r for r in rows if r["kind"] == "25 to 45 m"]
    out = dict(place="Tarawa lagoon anchorage, north of Betio", passes=passes, passes_in_all=len(passes),
               passes_with_a_vessel_found=sum(p["vessels_found"] > 0 for p in passes),
               passes_under_half_cloud=sum(p["cloud_pct"] < 50 for p in passes),
               passes_under_half_cloud_with_a_vessel_found=sum(p["cloud_pct"] < 50 and p["vessels_found"] > 0 for p in passes),
               vessels_of_25_to_45_m_found=len(small), of_which_compact=sum(r["lit"] <= 14 for r in small),
               their_lit_pixels=sorted(r["lit"] for r in small))
    json.dump(out, open(os.path.join(O, "ships_control.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "passes"}))


def signature():
    """The found vessels' own 20 m signatures, cut from the passes they were found in."""
    import rasterio
    res = json.load(open(os.path.join(D, "cand.json")))
    pats = []
    for s in json.load(open(os.path.join(O, "ships.json")))["vessels"]:
        r = [x for x in res if x.get("when") == s["when"] and s["tile"] == x["id"].split("_")[1]][0]
        with rasterio.Env(**ENV):
            with rasterio.open(r["href"]) as ds:
                a = ds.read(1).astype(np.float32)
                ci, ri = int((s["e"] - ds.transform.c) / 20), int((ds.transform.f - s["n"]) / 20)
        p = a[ri - 5:ri + 6, ci - 5:ci + 6] - np.median(a[ri - 30:ri + 31, ci - 30:ci + 31])
        p[p < 60] = 0
        pats.append(p)
    return pats


def plant_one(job, per=300):
    """Plant a vessel's signature at random places in one pass and see how many the 20 m stage keeps."""
    import rasterio
    it, pats = job
    rng = np.random.default_rng(zlib.crc32(it.id.encode()))
    try:
        with rasterio.Env(**ENV):
            with rasterio.open(it.assets["nir08"].href) as ds:
                a = ds.read(1)
                tr, crs = ds.transform, ds.crs.to_epsg()
    except Exception as e:
        return dict(id=it.id, error=str(e)[:100])
    v = a.astype(np.float32)
    rr, cc = rng.integers(100, a.shape[0] - 100, per), rng.integers(100, a.shape[1] - 100, per)
    ok = np.array([not (a[r - 80:r + 80:8, c - 80:c + 80:8] == 0).any() for r, c in zip(rr, cc)])
    rr, cc = rr[ok], cc[ok]
    sea = np.median(v[a > 0]) if (a > 0).any() else 0
    hidden = np.zeros(len(rr), bool)
    for k, (r, c) in enumerate(zip(rr, cc)):
        # cloud over the spot dims the vessel: nothing through cloud 0.15 brighter than the sea, in proportion below that;
        # and the open-water test asks for sea within 0.01 of its own brightness over nine tenths of the 640 m round it
        box = v[r - 16:r + 16, c - 16:c + 16]
        through = 1.0 - (float(np.median(v[r - 3:r + 4, c - 3:c + 4])) - sea) / 1500.0
        if through < 0.3 or float((np.abs(box - np.median(box)) > 100).mean()) > 0.1:
            hidden[k] = True
            continue
        p = pats[rng.integers(len(pats))] * min(through, 1.0)
        v[r - 5:r + 6, c - 5:c + 6] += p.T if rng.random() < 0.5 else p
    det = [x for x in detect(np.clip(v, 0, 65535).astype(np.uint16) * (a > 0)) if lone20(x)]
    quiet = len(det) - int((~hidden).sum()) <= 100
    dr, dc = np.array([x["r"] for x in det]), np.array([x["c"] for x in det])
    found = np.array([quiet and (not h) and len(dr) > 0 and bool((np.hypot(dr - r, dc - c) < 3).any()) for r, c, h in zip(rr, cc, hidden)])
    lon, lat = lonlat(crs, tr.c + cc * 20.0 + 10, tr.f - rr * 20.0 - 10)
    return dict(id=it.id, when=it.properties["datetime"][:19], lon=np.round(lon, 4).tolist(), lat=np.round(lat, 4).tolist(),
                found=found.astype(int).tolist())


def plant():
    pats = signature()
    its = items(window="%s/%s" % SEARCH) + items(window="%s/%s" % RETURN)
    t = time.time()
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(plant_one, [(i, pats) for i in its]))
    json.dump(res, open(os.path.join(D, "plant.json"), "w"))
    ok = [r for r in res if "found" in r]
    n = sum(len(r["found"]) for r in ok)
    print(len(ok), "passes,", n, "planted,", round(sum(sum(r["found"]) for r in ok) / max(n, 1), 3), "kept,", round(time.time() - t), "s")


XE, YE = np.arange(-178.0, -175.09, 0.1), np.arange(-0.9, 1.81, 0.1)


def expected(pl, season):
    """For each 6 nm cell, how many times a vessel that stayed there through the season would have been kept."""
    pl = [x for x in pl if season[0] <= x["when"][:10] <= season[1]]
    lon = np.concatenate([x["lon"] for x in pl])
    lat = np.concatenate([x["lat"] for x in pl])
    f = np.concatenate([x["found"] for x in pl]).astype(float)
    day = np.concatenate([[x["when"][:10]] * len(x["found"]) for x in pl])
    E = np.zeros((len(YE) - 1, len(XE) - 1))
    for d in sorted(set(day)):
        m = day == d
        n, _, _ = np.histogram2d(lat[m], lon[m], [YE, XE])
        k, _, _ = np.histogram2d(lat[m], lon[m], [YE, XE], weights=f[m])
        E += np.where(n >= 3, k / np.maximum(n, 1), 0)
    return E, len(pl), float(f.mean())


def main():
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    res = [r for r in json.load(open(os.path.join(D, "cand.json"))) if "cand" in r]
    every = sightings()
    inside = lambda d, s: s[0] <= d <= s[1]
    days = lambda keep: len(set(r["when"][:10] for r in res if keep(r)))
    mid = lambda r: r["id"].split("_")[1] in MIDDLE
    for r in every:
        north, east = (r["lat"] - HOWLAND[0]) * 60, (r["lon"] - HOWLAND[1]) * 60 * float(np.cos(np.radians(0.6)))
        r["nm_from_howland"] = round(float(np.hypot(north, east)), 1)
        r["bearing_from_howland"] = round(float(np.degrees(np.arctan2(east, north)) % 360))
        r["season"] = "search 2023" if inside(r["when"][:10], SEARCH) else "return 2024" if inside(r["when"][:10], RETURN) else \
            "control 2022" if inside(r["when"][:10], CONTROL) else "other"
    plain = lambda r: {k: v for k, v in r.items() if k != "chip"}
    rows = [r for r in every if r["setting"] == "open water"]
    out = dict(passes=len(res), first_day=min(r["when"][:10] for r in res), last_day=max(r["when"][:10] for r in res),
               days_with_a_pass=dict(search_2023_nine_tiles=days(lambda r: inside(r["when"][:10], SEARCH)),
                                     return_2024_nine_tiles=days(lambda r: inside(r["when"][:10], RETURN)),
                                     control_2022_nine_tiles=days(lambda r: inside(r["when"][:10], CONTROL)),
                                     middle_tiles_outside_the_2023_and_2024_seasons=days(lambda r: mid(r) and not inside(r["when"][:10], SEARCH) and not inside(r["when"][:10], RETURN)),
                                     middle_tiles_in_all=days(mid)),
               lone_objects_kept_at_20m=int(sum(r["kept_at_20m"] for r in res)), chips_measured=int(sum(len(r["cand"]) for r in res)),
               solid_and_vessel_sized=len(every),
               of_which=dict(in_a_cloud_field=sum(r["setting"] == "cloud field" for r in every),
                             in_a_pass_of_glint_or_noise=sum(r["setting"] == "glint or noise" for r in every),
                             on_open_water_but_diffuse=sum(r["setting"] == "diffuse" for r in every),
                             compact_on_open_water=len(rows)),
               vessels_by_season={k: sum(r["season"] == k for r in rows) for k in ("control 2022", "search 2023", "return 2024", "other")},
               vessels=[plain(r) for r in rows], not_vessels=[plain(r) for r in every if r not in rows])
    pair = [r for r in rows if r["season"] == "search 2023"]
    if len(pair) >= 2:
        a, b = pair[0], pair[1]
        out["the_two_of_november_2023"] = dict(
            nm_apart=round(float(np.hypot((a["lat"] - b["lat"]) * 60, (a["lon"] - b["lon"]) * 60)), 1),
            days_apart=round(float((np.datetime64(b["when"]) - np.datetime64(a["when"])) / np.timedelta64(1, "D")), 1),
            colour_second_over_first={k: round(b[k] / a[k], 2) for k in ("blue", "green", "red", "nir")})
    # what the sea-ending map of where_final.py gives the water round the two of November 2023 (its 40 leading blocks)
    wf = os.path.join(O, "where_final.csv")
    if len(pair) >= 2 and os.path.exists(wf):
        blocks = list(csv.DictReader(open(wf)))
        dist = lambda b: min(float(np.hypot((float(b["lat"]) - v["lat"]) * 60, (float(b["lon"]) - v["lon"]) * 60)) for v in pair[:2])
        out["map_weight_near_the_two_of_november_2023"] = {
            "within_%d_nm" % k: dict(blocks=sum(dist(b) <= k for b in blocks), pct_of_what_remains=round(sum(float(b["share_pct"]) for b in blocks if dist(b) <= k), 2),
                                     surveyed_by_waitt=round(max([float(b["share_of_block_surveyed_by_waitt"]) for b in blocks if dist(b) <= k] or [0]), 2))
            for k in (5, 10, 20)}
    p = os.path.join(D, "plant.json")
    maps = {}
    if os.path.exists(p):
        pl = [x for x in json.load(open(p)) if "found" in x]
        out["planting"] = dict(note="the found vessels' own 20 m signatures at random places in every pass, dimmed under cloud, counted "
                                    "when the 20 m stage keeps them on open water in a quiet pass; the 10 m stage is not simulated")
        for name, season in (("search 2023", SEARCH), ("return 2024", RETURN)):
            E, n, share = expected(pl, season)
            maps[name] = E
            seen = E >= 1
            out["planting"][name] = dict(
                passes=n, kept_share=round(share, 3),
                sq_nm_where_a_vessel_staying_put_would_be_kept_at_least_once=round(float(seen.sum() * 36.0 * np.cos(np.radians(0.5)))),
                times_kept_there_median=round(float(np.median(E[seen])), 1), times_kept_there_range=[round(float(E[seen].min()), 1), round(float(E[seen].max()), 1)])
        for v in rows:                       # on which pass days a vessel within 12 nm of each sighting would have been kept
            per = {}
            for x in pl:
                if v["season"] == ("search 2023" if inside(x["when"][:10], SEARCH) else "return 2024"):
                    m = np.hypot((np.array(x["lat"]) - v["lat"]) * 60, (np.array(x["lon"]) - v["lon"]) * 60) <= 12
                    a = per.setdefault(x["when"][:10], [0, 0])
                    a[0] += int(m.sum())
                    a[1] += int(np.array(x["found"])[m].sum())
            v["catch_pct_by_pass_day_within_12_nm"] = {k: round(100 * b / a) for k, (a, b) in sorted(per.items()) if a >= 5}
            v["sightings_expected_had_it_stayed_all_season"] = round(sum(b / a for a, b in per.values() if a >= 5), 1)
        out["vessels"] = [plain(r) for r in rows]
        west = (XE[:-1] >= -177.8) & (XE[:-1] < -176.95)
        lat = (YE[:-1] >= -0.05) & (YE[:-1] < 1.05)
        E = maps["search 2023"][np.ix_(lat, west)]
        out["planting"]["search 2023"]["band_25_to_70_nm_west_of_howland"] = dict(
            times_kept_median=round(float(np.median(E)), 1), times_kept_range=[round(float(E.min()), 1), round(float(E.max()), 1)],
            catch_chance_per_pass_day=round(float(np.median(E)) / out["days_with_a_pass"]["search_2023_nine_tiles"], 2))
        np.savez_compressed(os.path.join(O, "ships_expected.npz"), search_2023=maps["search 2023"], return_2024=maps["return 2024"], lon_edges=XE, lat_edges=YE)
    json.dump(out, open(os.path.join(O, "ships.json"), "w"), indent=1)
    with open(os.path.join(O, "ships.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[k for k in plain(every[-1]) if not k.startswith(("catch_", "sightings_exp"))] if every else ["when"], extrasaction="ignore")
        w.writeheader()
        for r in every:
            w.writerow(plain(r))
    print(json.dumps({k: v for k, v in out.items() if k not in ("vessels", "not_vessels")}, indent=1))
    for r in rows:
        print(r["when"][:16], r["tile"], "%.4fN %.4fW" % (r["lat"], -r["lon"]), r["kind"], "pk10", r["peak10"], "L", r["major_m"], "W", r["minor_m"],
              "solid", r["solid"], "rough", r["rough"], "lit", r["lit"], "bgrn", r["blue"], r["green"], r["red"], r["nir"], "others", r["others_kept_in_that_pass"],
              "| %.0f nm at %d from Howland" % (r["nm_from_howland"], r["bearing_from_howland"]), r["season"])
    if every:
        order = rows + [r for r in every if r not in rows]
        cols = 9
        rws = (len(order) + cols - 1) // cols
        fig, ax = plt.subplots(rws, cols, figsize=(2.2 * cols, 2.6 * rws), squeeze=False)
        for a in ax.ravel():
            a.axis("off")
        for a, r in zip(ax.ravel(), order):
            c = r["chip"].astype(np.float32)
            rgb = np.dstack([c[2], c[1], c[0]])
            a.imshow(np.clip((rgb - np.percentile(rgb, 2)) / 1500.0, 0, 1), interpolation="nearest")
            a.set_title("%s\n%.3fN %.3fW\n%s" % (r["when"][:10], r["lat"], -r["lon"], r["setting"]), fontsize=7,
                        color="tab:red" if r["setting"] == "open water" else "k")
        plt.tight_layout()
        plt.savefig(os.path.join(O, "ships_chips.png"), dpi=80)
        plt.close()
    fig, axs = plt.subplots(1, 2, figsize=(17, 7.2))
    for ax, name in zip(axs, ("search 2023", "return 2024")):
        if name in maps:
            im = ax.pcolormesh(XE, YE, maps[name], cmap="Greys", vmin=0, vmax=14)
            plt.colorbar(im, ax=ax, shrink=0.75, label="times a vessel staying there all season would have been kept")
        for (la, lo), nmn in ((HOWLAND, "Howland"), (BAKER, "Baker")):
            ax.plot(lo, la, "k^", ms=9)
            ax.annotate(nmn, (lo, la), textcoords="offset points", xytext=(6, 6))
        for r in rows:
            if r["season"] == name:
                ax.plot(r["lon"], r["lat"], "o", color="tab:red", ms=9, mec="k")
                ax.annotate(r["when"][:10], (r["lon"], r["lat"]), textcoords="offset points", xytext=(8, -4), fontsize=9, color="tab:red")
        ax.set_xlim(-178.0, -175.1)
        ax.set_ylim(-0.9, 1.8)
        ax.set_aspect(1.0)
        ax.set_xlabel("longitude")
        ax.set_ylabel("latitude")
        ax.set_title("Vessels found in Sentinel-2 passes, " + name, fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "ships.png"), dpi=90)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    {"scan": scan, "chips": chips, "control": control, "plant": plant}.get(cmd, main)()
