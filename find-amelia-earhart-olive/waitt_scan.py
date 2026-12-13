#!/usr/bin/env python3
"""A second look at the Waitt 2009 side-scan imagery: compact, isolated, aircraft-sized returns with a shadow.

The Waitt Institute's analysts reviewed this imagery in 2009 and reported no aircraft. The mosaics are
public at 1 m (waitt_fetch.py tif). This script scans all of them the same way and lists what a reviewer
would want to look at again. It does not identify anything.

In these mosaics a strong return is dark and an acoustic shadow (no return) is white. A Lockheed 10E is
11.8 m long with a 16.8 m span. The scan looks for

  a dark patch    40 to 700 sq m, no longer than 45 m, at least 3 local standard deviations darker than
                  its surroundings after 2 m smoothing
  with a shadow   a white patch of at least 10 sq m (2 standard deviations lighter) touching it or within 6 m
  on its own      the group of dark patches it belongs to (joined across gaps of up to 16 m) is no longer
                  than 70 m: the beaded line under the vehicle's track, seams between passes and rock
                  outcrops are long chains or crowds of such patches

and scores each by how dark, how white and how close to the aircraft's size. Positions come from each
matching 4 m grid's north-west corner in the archive listing (UTM zone 1N, WGS84), one pixel per metre.

Usage: python3 waitt_scan.py            scan every image in data/mgds/tif, write out/waitt_candidates.csv
       python3 waitt_scan.py part 0/3   one of three copies sharing the scan (then run once without it)
       python3 waitt_scan.py sheet N    draw the N best as image chips (out/waitt_sheet.png)
Data: Waitt, Rissolo and Dessner, MGDS, doi:10.1594/IEDA/314108, CC BY-NC-SA 3.0 US. Chips drawn from it
carry the same licence.
"""
import csv
import glob
import os
import sys
import time
import warnings

import numpy as np
from scipy import ndimage

import waitt_fetch

warnings.filterwarnings("ignore")
H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
T = os.path.join(H, "data", "mgds", "tif")
TILE, PAD = 4096, 160
Z_DARK, Z_WHITE, Z_GROUP, GROUP_MAX, MIN_SHADOW, SIGMA = -3.0, 2.0, -2.5, 70, 10, 2.0
MIN_WIDTH = 4.5            # metres
COARSE = 128               # metres: cells of the map of where a target could not stand out
FIELDS = ["block", "col", "row", "utm_e", "utm_n", "lat", "lon", "area_m2", "length_m", "width_m", "z_dark", "shadow_m2", "z_white",
          "neighbours_150m", "group_m", "edge_m", "score"]


def solid(r):
    """Not a streak: single pings of interference draw lines a metre or two wide across the track."""
    return float(r["width_m"]) >= MIN_WIDTH


def bounds():
    """Bounds from the 4 m grids of the same names.  The archive's listing for four of the images disagrees
    with their grids (three are transposed: Sand, R305); R311 shows the images share the grids' north-west
    corner, one image pixel per metre."""
    return {f["name"].split(".")[0]: f for f in waitt_fetch.listing("grd")}


def scan_tile(a, x0, y0):
    """Candidates in one tile; a is uint8.  Blank areas are 255, the same white as a deep shadow, so a
    white area counts as blank only when it is larger than 400 sq m."""
    w255 = a == 255
    if w255.mean() > 0.98:
        return [], None
    wl_, wn_ = ndimage.label(w255)
    big = np.concatenate([[False], ndimage.sum(w255, wl_, np.arange(1, wn_ + 1)) > 400]) if wn_ else np.array([False])
    ok = ~big[wl_]
    del wl_
    f = a.astype(np.float32)
    fill = float(np.median(f[ok]))
    f = np.where(ok, f, fill)
    s = ndimage.gaussian_filter(f, SIGMA)
    m = ndimage.uniform_filter(s, 121)
    v = ndimage.uniform_filter(s * s, 121) - m * m
    sd = np.sqrt(np.clip(v, 4.0, None))
    z = (s - m) / sd
    okk = ndimage.binary_erosion(ok, iterations=6)
    dark = (z < Z_DARK) & okk
    white = (z > Z_WHITE) & ok
    # what a patch belongs to: every moderately dark cell, joined across gaps of up to 16 m.  The beaded
    # line under the vehicle's track, seams and outcrops come out as long or large groups.
    grp, ngrp = ndimage.label(ndimage.maximum_filter(((z < Z_GROUP) & ok).astype(np.uint8), size=17) > 0)
    gsl = ndimage.find_objects(grp)
    gext = np.array([0] + [max(g[0].stop - g[0].start, g[1].stop - g[1].start) - 16 for g in gsl])
    c = slice(PAD, PAD + TILE)
    k = TILE // COARSE
    coarse = np.stack([v[c, c].reshape(k, COARSE, k, COARSE).mean((1, 3)) for v in
                       (ok.astype(np.float32), ((gext > GROUP_MAX)[grp] & ok).astype(np.float32), np.where(ok, sd, 0).astype(np.float32))])
    lab, n = ndimage.label(dark)
    if n == 0:
        return [], coarse
    idx = np.arange(1, n + 1)
    area = ndimage.sum(dark, lab, idx)
    cen = np.array(ndimage.center_of_mass(dark, lab, idx))
    sl = ndimage.find_objects(lab)
    zmin = ndimage.minimum(z, lab, idx)
    edge = None
    out = []
    for i in np.nonzero((area >= 40) & (area <= 700))[0]:
        ys, xs = sl[i]
        h, w = ys.stop - ys.start, xs.stop - xs.start
        if max(h, w) > 45:
            continue
        cy, cx = cen[i]
        if not (PAD <= cy < a.shape[0] - PAD and PAD <= cx < a.shape[1] - PAD):
            continue                                       # the neighbouring tile owns it
        g = grp[ys.start + np.argmax(lab[ys, xs] == i + 1) // w, xs.start + np.argmax(lab[ys, xs] == i + 1) % w]
        extent = gext[g]
        if extent > GROUP_MAX:
            continue
        y0_, y1_, x0_, x1_ = max(ys.start - 30, 0), ys.stop + 30, max(xs.start - 30, 0), xs.stop + 30
        blob = lab[y0_:y1_, x0_:x1_] == i + 1
        near = ndimage.binary_dilation(blob, iterations=6)
        wl, wn = ndimage.label(white[y0_:y1_, x0_:x1_])
        best_a, best_z = 0, 0.0
        for j in np.unique(wl[near & (wl > 0)]):
            wa = int((wl == j).sum())
            if wa > best_a:
                best_a, best_z = wa, float(z[y0_:y1_, x0_:x1_][wl == j].max())
        if best_a < MIN_SHADOW:
            continue
        yy, xx = np.nonzero(blob)
        c = np.cov(np.vstack([xx, yy]))
        ev = np.sqrt(np.clip(np.linalg.eigvalsh(c), 0.1, None)) * 4.0
        length, width = float(ev[1]), float(ev[0])
        d = np.hypot(cen[:, 0] - cy, cen[:, 1] - cx)
        nb = int(((d < 150) & (area >= 40)).sum()) - 1
        if edge is None:
            edge = ndimage.distance_transform_edt(ok)
        size_fit = np.exp(-0.5 * ((np.log(area[i]) - np.log(150.0)) / 0.9) ** 2)
        score = (-float(zmin[i]) - 3.0) + 0.6 * (best_z - 2.0) + 3.0 * size_fit + 0.5 * min(best_a / area[i], 2.0) - 0.2 * nb
        out.append(dict(col=int(round(x0 + cx)), row=int(round(y0 + cy)), area_m2=int(area[i]), length_m=round(length, 1), width_m=round(width, 1),
                        z_dark=round(float(zmin[i]), 2), shadow_m2=best_a, z_white=round(best_z, 2), neighbours_150m=nb, group_m=int(extent),
                        edge_m=int(edge[int(cy), int(cx)]), score=round(float(score), 3)))
    return out, coarse


def scan(path, b):
    import rasterio
    from rasterio.windows import Window
    rows = []
    with rasterio.open(path) as ds:
        W, Hh = ds.width, ds.height
        k = TILE // COARSE
        cmap = np.zeros((3, -(-Hh // TILE) * k, -(-W // TILE) * k), np.float32)
        for y in range(0, Hh, TILE):
            for x in range(0, W, TILE):
                xa, ya = max(x - PAD, 0), max(y - PAD, 0)
                xb, yb = min(x + TILE + PAD, W), min(y + TILE + PAD, Hh)
                a = ds.read(1, window=Window(xa, ya, xb - xa, yb - ya))
                if a.min() == 255:
                    continue
                a = np.pad(a, ((ya - (y - PAD), (y + TILE + PAD) - yb), (xa - (x - PAD), (x + TILE + PAD) - xb)), constant_values=255)
                r, coarse = scan_tile(a, x - PAD, y - PAD)
                rows += r
                if coarse is not None:
                    cmap[:, y // COARSE:y // COARSE + k, x // COARSE:x // COARSE + k] = coarse
    for r in rows:                                          # 1 m pixels from the north-west corner of the 4 m grid
        r["utm_e"] = round(b["west"] + r["col"] + 0.5, 1)
        r["utm_n"] = round(b["north"] - r["row"] - 0.5, 1)
    return rows, cmap


def main(part=""):
    """`part` lets several copies share the work: each takes every image whose number in the sorted list
    falls to it (for example 0/3, 1/3, 2/3) and writes its own files; a run without it gathers them."""
    from pyproj import Transformer
    tr = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True)
    B = bounds()
    sdir = os.path.join(H, "data", "mgds", "scan")
    os.makedirs(sdir, exist_ok=True)
    paths = sorted(glob.glob(os.path.join(T, "*.tif")))
    if part:
        i, n = (int(v) for v in part.split("/"))
        paths = paths[i::n]
    for path in paths:
        name = os.path.basename(path).split(".")[0]
        out = os.path.join(sdir, name + ".csv")
        if os.path.exists(out) or name not in B or time.time() - os.path.getmtime(path) < 20:
            continue
        try:
            rows, cmap = scan(path, B[name])
        except Exception as e:                              # a file still being written, or unreadable
            print("  skipped %s: %s" % (name, repr(e)[:80]), flush=True)
            continue
        os.makedirs(os.path.join(H, "data", "mgds", "hide"), exist_ok=True)
        np.savez_compressed(os.path.join(H, "data", "mgds", "hide", name + ".npz"), cmap=cmap, west=B[name]["west"], north=B[name]["north"])
        for r in rows:
            lon, lat = tr.transform(r["utm_e"], r["utm_n"])
            r.update(block=name, lat=round(lat, 5), lon=round(lon if lon < 0 else lon - 360, 5))
        with open(out + ".tmp", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            w.writeheader()
            w.writerows(rows)
        os.replace(out + ".tmp", out)
        print("%-28s %4d candidates" % (name, len(rows)), flush=True)
    if part:
        return
    allrows = []
    done = sorted(glob.glob(os.path.join(sdir, "*.csv")))
    for p in done:
        allrows += list(csv.DictReader(open(p)))
    with open(os.path.join(O, "waitt_candidates_all.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(allrows)
    top = sorted((r for r in allrows if solid(r)), key=lambda r: -float(r["score"]))[:300]
    with open(os.path.join(O, "waitt_candidates.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(top)
    print("images scanned %d, candidates %d, of them not streaks %d; the best 300 are in out/waitt_candidates.csv" % (
        len(done), len(allrows), sum(solid(r) for r in allrows)))


def sheet(n, start=0, name="waitt_sheet.png", half=48, src="waitt_candidates_all.csv"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import rasterio
    from rasterio.windows import Window
    rows = sorted((r for r in csv.DictReader(open(os.path.join(O, src))) if solid(r)), key=lambda r: -float(r["score"]))[start:start + n]
    cols = 6
    fig, axes = plt.subplots(int(np.ceil(len(rows) / cols)), cols, figsize=(cols * 2.7, np.ceil(len(rows) / cols) * 2.9), squeeze=False)
    for ax in np.ravel(axes):
        ax.axis("off")
    for k, (ax, r) in enumerate(zip(np.ravel(axes), rows)):
        with rasterio.open(os.path.join(T, r["block"] + ".tif")) as ds:
            c, w_ = int(r["col"]), int(r["row"])
            a = ds.read(1, window=Window(c - half, w_ - half, 2 * half, 2 * half), boundless=True, fill_value=255)
        ax.imshow(a, cmap="gray", vmin=60, vmax=255, interpolation="nearest")
        ax.set_title("#%d %s\n%s sq m, %s x %s m, %s sd" % (start + k + 1, r["block"].replace("Block_", "").replace("_Mosaic", "")[:14], r["area_m2"],
                                                         r["length_m"], r["width_m"], r["z_dark"]), fontsize=7)
    fig.suptitle("Waitt 2009 side-scan (doi:10.1594/IEDA/314108, CC BY-NC-SA 3.0 US): %d m chips at 1 m, dark is a strong return, white a shadow" % (2 * half), fontsize=8)
    plt.tight_layout()
    plt.savefig(name if os.path.isabs(name) else os.path.join(O, name), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "sheet":
        sheet(int(sys.argv[2]), *(int(v) for v in sys.argv[3:4]), **({"name": sys.argv[4]} if len(sys.argv) > 4 else {}))
    elif len(sys.argv) > 2 and sys.argv[1] == "part":
        main(sys.argv[2])
    else:
        main()
