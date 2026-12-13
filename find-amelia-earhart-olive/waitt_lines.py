#!/usr/bin/env python3
"""How well was each part of the Waitt footprint seen?  Passes and ranges from the raw files' own tracks.

A side-scan sonar sees poorly straight below itself (no shadow, compressed geometry) and at the far edge of
its range (weak, noisy). A search plans its lines so that every spot is seen at a good range by some pass.
The archive lists a start and a stop position for each of the 13,817 ten-minute raw files. Joining them
gives the vehicle's tracks. For every 40 m cell this script counts the passes that held it

  at a good range    75 to 550 m to the side (the record reaches 600 m; the vehicle flew about 60 m up)
  only poorly        under the vehicle (less than 75 m to the side) or at the edge (550 to 600 m)

and reports, inside the footprint of the published mosaics (waitt_cover.py), the share of seabed with no
pass at a good range. Tracks are straight chords between the listed positions, so turns are cut short and a
few files with wild positions are left out (their coverage is unknown, counted as none).

Writes out/waitt_lines.json, out/waitt_lines.npz (per 2 nm model cell: share with data, share with a good
look), out/waitt_lines_class.npz (the class of every 40 m cell) and out/waitt_lines.png.
"""
import json
import os

import numpy as np
from pyproj import Transformer

import waitt_cover
import waitt_raw
import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
CELL = 40.0
NM = 1852.0
REACH, NEAR, FAR = 600.0, 75.0, 550.0


def main():
    segs = [s for s in waitt_raw.segments()]
    S = np.array([[s["x0"], s["y0"], s["x1"], s["y1"]] for s in segs])
    L = np.hypot(S[:, 2] - S[:, 0], S[:, 3] - S[:, 1])
    use = (L > 50) & (L < 2500)
    count, (X0, Y0, fc), _ = waitt_cover.footprint()             # 20 m cells, row 0 at the south edge
    foot = count > 0
    nx, ny = int(foot.shape[1] * fc / CELL) + 1, int(foot.shape[0] * fc / CELL) + 1
    k = int(CELL / fc)
    f50 = foot[:foot.shape[0] // k * k, :foot.shape[1] // k * k].reshape(foot.shape[0] // k, k, foot.shape[1] // k, k).mean((1, 3)) >= 0.5
    data = np.zeros((ny, nx), bool)
    data[:f50.shape[0], :f50.shape[1]] = f50
    n_all = np.zeros((ny, nx), np.uint8)
    n_good = np.zeros((ny, nx), np.uint8)
    xs = X0 + (np.arange(nx) + 0.5) * CELL
    ys = Y0 + (np.arange(ny) + 0.5) * CELL
    for (x0, y0, x1, y1), ok in zip(S, use):
        if not ok:
            continue
        i0, i1 = int((min(x0, x1) - REACH - X0) / CELL), int((max(x0, x1) + REACH - X0) / CELL) + 1
        j0, j1 = int((min(y0, y1) - REACH - Y0) / CELL), int((max(y0, y1) + REACH - Y0) / CELL) + 1
        i0, j0, i1, j1 = max(i0, 0), max(j0, 0), min(i1, nx), min(j1, ny)
        if i0 >= i1 or j0 >= j1:
            continue
        gx, gy = np.meshgrid(xs[i0:i1], ys[j0:j1])
        dx, dy = x1 - x0, y1 - y0
        t = ((gx - x0) * dx + (gy - y0) * dy) / (dx * dx + dy * dy)
        inside = (t >= 0) & (t <= 1)                               # abeam of the track, not off its ends
        d = np.abs((gx - x0) * dy - (gy - y0) * dx) / np.hypot(dx, dy)
        n_all[j0:j1, i0:i1] += (inside & (d < REACH)).astype(np.uint8)
        n_good[j0:j1, i0:i1] += (inside & (d > NEAR) & (d < FAR)).astype(np.uint8)
    a = CELL ** 2 / NM ** 2
    fp = data.sum() * a
    out = dict(raw_files=len(segs), files_used=int(use.sum()), files_left_out=int((~use).sum()), track_km=round(float(L[use].sum() / 1000), 0),
               reach_m=REACH, good_range_m=[NEAR, FAR], cell_m=CELL, footprint_sq_nm=round(float(fp), 1))
    out["share_of_footprint"] = {
        "no pass listed within reach": round(float((data & (n_all == 0)).sum() * a / fp), 4),
        "held only under the vehicle or at the edge": round(float((data & (n_all > 0) & (n_good == 0)).sum() * a / fp), 4),
        "one pass at a good range": round(float((data & (n_good == 1)).sum() * a / fp), 4),
        "two passes at a good range": round(float((data & (n_good == 2)).sum() * a / fp), 4),
        "three or more": round(float((data & (n_good >= 3)).sum() * a / fp), 4)}
    out["sq_nm_without_a_good_look"] = round(float((data & (n_good == 0)).sum() * a), 1)
    out["swath_sq_nm_outside_the_mosaics"] = round(float((~data & (n_all > 0)).sum() * a), 1)
    # line spacing: across-track distance from each chord's middle to the nearest other chord abeam of it
    mid = np.c_[(S[use, 0] + S[use, 2]) / 2, (S[use, 1] + S[use, 3]) / 2]
    A = S[use]
    sp = []
    for q in range(0, len(mid), 7):
        mx, my = mid[q]
        dx, dy = A[:, 2] - A[:, 0], A[:, 3] - A[:, 1]
        t = ((mx - A[:, 0]) * dx + (my - A[:, 1]) * dy) / (dx * dx + dy * dy)
        d = np.abs((mx - A[:, 0]) * dy - (my - A[:, 1]) * dx) / np.hypot(dx, dy)
        d = d[(t >= 0) & (t <= 1) & (d > 30)]
        if len(d):
            sp.append(d.min())
    sp = np.array(sp)
    out["distance_to_next_track_m_p10_p50_p90"] = [round(float(v)) for v in np.percentile(sp[sp < 3000], [10, 50, 90])]
    print(json.dumps({k: v for k, v in out.items()}, indent=1))

    # into the model frame
    tr = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True)

    def to_model(mask):
        jj, ii = np.nonzero(mask)
        lon, lat = tr.transform(xs[ii], ys[jj])
        lon = np.where(lon > 0, lon - 360.0, lon)
        ex = (lon - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0]))
        nn = (lat - where.HOWLAND[0]) * where.NM_PER_DEG
        h, _, _ = np.histogram2d(nn, ex, bins=[where.Y_EDGES, where.X_EDGES])
        return np.clip(h * a / where.CELL ** 2, 0, 1).astype(np.float32)
    m_data, m_good = to_model(data), to_model(data & (n_good > 0))
    np.savez_compressed(os.path.join(O, "waitt_lines.npz"), data=m_data, good=m_good, none=to_model(data & (n_all == 0)))
    cls8 = np.full((ny, nx), 255, np.uint8)                 # per 40 m cell: 0 no track listed, 1 poor only, 2 one good pass, 3 two or more
    cls8[data & (n_all == 0)] = 0
    cls8[data & (n_all > 0) & (n_good == 0)] = 1
    cls8[data & (n_good == 1)] = 2
    cls8[data & (n_good >= 2)] = 3
    np.savez_compressed(os.path.join(O, "waitt_lines_class.npz"), cls=cls8, origin=np.array([X0, Y0, CELL]))
    json.dump(out, open(os.path.join(O, "waitt_lines.json"), "w"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    cls = np.where(cls8 == 255, np.nan, cls8.astype(float))
    fig, ax = plt.subplots(1, 2, figsize=(13, 9), gridspec_kw=dict(width_ratios=[1, 1.25]))
    cm = ListedColormap(["#d62728", "#ff9f1c", "#9ecae1", "#2c5d8a"])
    ext = [(xs[0] - 20) / 1000, (xs[-1] + 20) / 1000, (ys[0] - 20) / 1000, (ys[-1] + 20) / 1000]
    ax[0].imshow(cls[::4, ::4], origin="lower", extent=ext, cmap=cm, vmin=0, vmax=3, interpolation="nearest")
    ax[0].set_title("the whole footprint", fontsize=9)
    jj, ii = np.nonzero(data)
    cy, cx = int(np.median(jj)), int(np.median(ii))
    w = 200
    ax[1].imshow(cls[cy - w:cy + w, cx - w:cx + w], origin="lower", cmap=cm, vmin=0, vmax=3, interpolation="nearest",
                 extent=[xs[cx - w] / 1000, xs[cx + w] / 1000, ys[cy - w] / 1000, ys[cy + w] / 1000])
    ax[1].set_title("16 km x 16 km in the middle", fontsize=9)
    for a_ in ax:
        a_.set_xlabel("UTM zone 1N easting, km")
        a_.set_ylabel("northing, km")
        a_.set_aspect("equal")
    fig.suptitle("Waitt 2009 side-scan: passes that held each 40 m of seabed at a good range (75 to 550 m)\n"
                 "red: no track listed within reach   orange: only under the vehicle or at the edge   light blue: one pass   dark blue: two or more", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_lines.png"), dpi=105)


if __name__ == "__main__":
    main()
