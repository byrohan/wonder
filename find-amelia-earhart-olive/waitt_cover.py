#!/usr/bin/env python3
"""Where the 2009 Waitt sonar actually has data, against the published chart's grey area.

Sections 53 to 58 took sonar coverage from the grey of a published chart (Nauticos and Waitt combined,
"3,610 sq nm"), registered on two island marks. The Waitt half of that survey is public as side-scan
mosaics (waitt_fetch.py). This script reads the 100 grids at 4 m and measures, in the same map frame:

  footprint   cells that hold side-scan data, at 20 m, in UTM zone 1N; area in square nautical miles
  gaps        cells with no data that lie inside the surveyed outline (closing the footprint over 400 m):
              the strips a sonar "saw" on the chart but has no return from
  chart       how the footprint sits against the chart's grey as registered in where.py: how much of the
              footprint the grey contains, and how much of the grey is not Waitt (Nauticos or misregistration)

Writes out/waitt_cover.json, out/waitt_cover.npz (data fraction per 2 nm model cell) and out/waitt_cover.png.
Data: Waitt, Rissolo and Dessner, MGDS, doi:10.1594/IEDA/314653, CC BY-NC-SA 3.0 US.
"""
import glob
import gzip
import io
import json
import os

import numpy as np
from pyproj import Transformer
from scipy import ndimage
from scipy.io import netcdf_file

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
G = os.path.join(H, "data", "mgds", "grd")
CELL = 20.0                # metres
NM = 1852.0


def read(path):
    raw = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    with netcdf_file(io.BytesIO(raw), mmap=False) as f:
        v = f.variables
        nx, ny = (int(a) for a in v["dimension"][:])
        x0, x1 = (float(a) for a in v["x_range"][:])
        y0, y1 = (float(a) for a in v["y_range"][:])
        z = np.array(v["z"][:], dtype=np.float32).reshape(ny, nx)        # row 0 is the north edge
    return z, (x0, x1, y0, y1)


def footprint():
    """Cells of 20 m that hold side-scan data in at least one grid.  Returns (count of grids per cell with
    row 0 at the south edge, (west, south, cell), per-block notes).  Cached in data/mgds/footprint.npz."""
    cache = os.path.join(H, "data", "mgds", "footprint.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["count"], tuple(float(v) for v in z["origin"]), z["per"].item()
    files = sorted(glob.glob(os.path.join(G, "*.grd*")))
    assert files, "run waitt_fetch.py grd first"
    blocks = []
    for p in files:
        z, b = read(p)
        ok = np.isfinite(z) & (z > 0)
        blocks.append((os.path.basename(p).split(".")[0], b, ok))
    X0 = min(b[0] for _, b, _ in blocks)
    X1 = max(b[1] for _, b, _ in blocks)
    Y0 = min(b[2] for _, b, _ in blocks)
    Y1 = max(b[3] for _, b, _ in blocks)
    nx, ny = int(np.ceil((X1 - X0) / CELL)) + 1, int(np.ceil((Y1 - Y0) / CELL)) + 1
    count = np.zeros((ny, nx), np.uint8)                  # how many blocks hold data in the cell
    per = {}
    for name, (x0, x1, y0, y1), ok in blocks:
        h, w = ok.shape
        sx, sy = (x1 - x0) / w, (y1 - y0) / h
        ys, xs = np.nonzero(ok)
        cx = ((x0 + (xs + 0.5) * sx - X0) / CELL).astype(int)
        cy = ((y1 - (ys + 0.5) * sy - Y0) / CELL).astype(int)        # y up
        n = np.zeros((ny, nx), np.uint16)
        np.add.at(n, (cy, cx), 1)
        full = (CELL / sx) * (CELL / sy)
        m = n >= 0.5 * full
        count += m
        per[name] = dict(sq_nm=round(float(m.sum() * CELL ** 2 / NM ** 2), 1), data_share_of_grid=round(float(ok.mean()), 3),
                         node_m=round(sx, 2), west=x0, east=x1, south=y0, north=y1)
    np.savez_compressed(cache, count=count, origin=np.array([X0, Y0, CELL]), per=np.array(per, dtype=object))
    return count, (X0, Y0, CELL), per


def main():
    count, (X0, Y0, _), per = footprint()
    ny, nx = count.shape
    X1, Y1 = X0 + (nx - 1) * CELL, Y0 + (ny - 1) * CELL
    blocks = per
    foot = count > 0
    area = foot.sum() * CELL ** 2 / NM ** 2
    r = int(400 / CELL)
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    disk = xx ** 2 + yy ** 2 <= r ** 2
    small = foot[::2, ::2]                                # closing at 40 m to keep it quick
    d2 = disk[::2, ::2]
    closed = ndimage.binary_closing(small, structure=d2, border_value=0)
    closed = ndimage.binary_fill_holes(closed)
    gaps = closed & ~small
    lab, ng = ndimage.label(gaps)
    sizes = ndimage.sum(gaps, lab, range(1, ng + 1)) * (2 * CELL) ** 2 / NM ** 2 if ng else np.array([])
    out = dict(blocks=len(blocks), footprint_sq_nm=round(float(area), 1), covered_twice_or_more_sq_nm=round(float((count > 1).sum() * CELL ** 2 / NM ** 2), 1),
               surveyed_outline_sq_nm=round(float(closed.sum() * (2 * CELL) ** 2 / NM ** 2), 1),
               gaps_inside_outline_sq_nm=round(float(gaps.sum() * (2 * CELL) ** 2 / NM ** 2), 1),
               gaps_share_of_outline=round(float(gaps.sum() / max(closed.sum(), 1)), 4),
               gaps_over_0p1_sq_nm=int((sizes > 0.1).sum()), largest_gaps_sq_nm=[round(float(v), 2) for v in sorted(sizes, reverse=True)[:10]],
               utm_bounds=[X0, X1, Y0, Y1], per_block=per)
    print("blocks %d | footprint %.0f sq nm | seen twice %.0f | outline %.0f | gaps inside %.1f sq nm (%.1f%%), %d over 0.1 sq nm" % (
        len(blocks), area, out["covered_twice_or_more_sq_nm"], out["surveyed_outline_sq_nm"], out["gaps_inside_outline_sq_nm"],
        100 * out["gaps_share_of_outline"], out["gaps_over_0p1_sq_nm"]))

    # into the model frame: data fraction per 2 nm cell
    tr = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True)
    ys, xs = np.nonzero(foot)
    lon, lat = tr.transform(X0 + (xs + 0.5) * CELL, Y0 + (ys + 0.5) * CELL)
    lon = np.where(lon > 0, lon - 360.0, lon)
    ex = (lon - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0]))
    ny_ = (lat - where.HOWLAND[0]) * where.NM_PER_DEG
    hcell, _, _ = np.histogram2d(ny_, ex, bins=[where.Y_EDGES, where.X_EDGES])
    frac = np.clip(hcell * CELL ** 2 / NM ** 2 / where.CELL ** 2, 0, 1)
    al, ac = where.to_line(ex, ny_)
    out["along_line_nm_p1_p50_p99"] = [round(float(v), 1) for v in np.percentile(al, [1, 50, 99])]
    out["across_line_nm_p1_p50_p99"] = [round(float(v), 1) for v in np.percentile(ac, [1, 50, 99])]
    out["nearest_to_howland_nm"] = round(float(np.hypot(ex, ny_).min()), 1)
    grey, fit = where.chart_mask()
    a_w, a_g = frac.sum() * where.CELL ** 2, grey.sum() * where.CELL ** 2
    both = np.minimum(frac, grey).sum() * where.CELL ** 2
    out["chart"] = dict(grey_sq_nm=round(float(a_g)), waitt_data_sq_nm=round(float(a_w)), in_both_sq_nm=round(float(both)),
                        share_of_waitt_data_inside_grey=round(float(both / a_w), 3), share_of_grey_with_waitt_data=round(float(both / a_g), 3),
                        waitt_data_outside_grey_sq_nm=round(float(a_w - both)), grey_without_waitt_data_sq_nm=round(float(a_g - both)))
    # does a shift of the chart improve the match?  (a registration check)
    best = (0, 0, both)
    for dy in range(-4, 5):
        for dx in range(-4, 5):
            s = np.minimum(frac, np.roll(np.roll(grey, dy, 0), dx, 1)).sum() * where.CELL ** 2
            if s > best[2] + 1e-9:
                best = (dx, dy, s)
    out["chart"]["best_shift_of_grey_cells_east_north"] = [best[0], best[1]]
    out["chart"]["in_both_at_best_shift_sq_nm"] = round(float(best[2]))
    print("line frame: along %s, across %s, nearest to Howland %.1f nm" % (out["along_line_nm_p1_p50_p99"], out["across_line_nm_p1_p50_p99"], out["nearest_to_howland_nm"]))
    print("chart:", out["chart"])
    np.savez_compressed(os.path.join(O, "waitt_cover.npz"), frac=frac.astype(np.float32))
    json.dump(out, open(os.path.join(O, "waitt_cover.json"), "w"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 9))
    ext = [where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]]
    ax.imshow(np.ma.masked_less(frac, 0.02), origin="lower", extent=ext, cmap="Blues", vmin=0, vmax=1)
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    ax.contour(xc, yc, grey, levels=[0.5], colors="0.3", linewidths=0.9)
    ax.plot(0, 0, "r^")
    ax.annotate("Howland", (0, 0), xytext=(5, 0), textcoords="offset points", fontsize=8)
    ax.plot(*where.BAKER_XY, "r^")
    ax.annotate("Baker", where.BAKER_XY, xytext=(5, 0), textcoords="offset points", fontsize=8)
    ax.set_xlim(-90, 30)
    ax.set_ylim(-70, 100)
    ax.set_aspect("equal")
    ax.set_xlabel("nm east of Howland")
    ax.set_ylabel("nm north of Howland")
    ax.set_title("Blue: Waitt 2009 side-scan data (share of each 2 nm cell)\nline: the grey of the published combined chart as registered in where.py", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_cover.png"), dpi=110)


if __name__ == "__main__":
    main()
