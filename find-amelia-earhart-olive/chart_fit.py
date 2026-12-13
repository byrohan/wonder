#!/usr/bin/env python3
"""Is the sonar mosaic on the published chart drawn to the same scale as the chart's own islands?

where.py placed the grey mosaic of the Nauticos/Waitt chart by the chart's marks for Howland and Baker
(4.786 pixels per nm).  Pink 2 (R381, R382) matched the seabed texture of the 2009 Waitt images to the chart
and found 5.14 pixels per nm for that layer.  This is a separate test with no texture in it: the outline.
The raw Waitt records give the ground the 2009 survey covered (out/waitt_hide.npz, every 128 m).  For a
trial placing (scale, turn, shift) the score is

    the share of Waitt ground that lands on grey
  + the share of the grey south of Howland (where only the 2009 survey worked) that has Waitt ground under it.

    python3 chart_fit.py        # out/chart_fit.json, out/chart_fit.png

It also checks three things that do not depend on the Waitt data: the edges of the chart's shaded "Marine
Protected Area" (the monument boundary, about 50 nm from the islands), the area printed on the chart
(3,610 sq nm) and Nauticos's own figure for its three expeditions (1,860 sq nm).
"""
import json
import os

import numpy as np

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RES = 0.05               # nm, raster of the Waitt ground


def load():
    from PIL import Image
    from pyproj import Transformer
    from scipy import ndimage as ndi
    _, fit = where.chart_mask()
    a = np.array(Image.open(os.path.join(where.D, "chart.jpg")).convert("RGB")).astype(float)
    grey = (np.ptp(a, 2) < 20) & (a.mean(2) > 45)
    lab, _ = ndi.label(grey)
    sz = np.bincount(lab.ravel())
    sz[0] = 0
    grey = lab == sz.argmax()
    z = np.load(os.path.join(O, "waitt_hide.npz"))
    lon, lat = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True).transform(z["east_m"], z["north_m"])
    lon = np.where(lon > 0, lon - 360, lon)
    X = (lon - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0]))
    Y = (lat - where.HOWLAND[0]) * 60
    x0, y0 = X.min() - 2, Y.min() - 2
    W = np.zeros((int((Y.max() + 2 - y0) / RES) + 1, int((X.max() + 2 - x0) / RES) + 1), bool)
    W[((Y - y0) / RES).astype(int), ((X - x0) / RES).astype(int)] = True
    W = ndi.binary_dilation(W, iterations=2)            # a 128 m tile is 0.07 nm; close the raster
    return a, grey, fit, X, Y, W, (x0, y0)


def make_score(grey, how, X, Y, W, org, south_only=True):
    rng = np.random.default_rng(5)
    pick = rng.choice(len(X), min(len(X), 40000), replace=False)
    Xs, Ys = X[pick], Y[pick]
    zone = grey.copy()
    zone[:int(how[1]) + 10, :] = False                  # chart rows south of Howland
    gy, gx = np.nonzero(zone)

    def score(p, full=False):
        scale, rot, dx, dy = p
        th = np.radians(rot)
        c, s = np.cos(th), np.sin(th)
        px = how[0] + dx + scale * (Xs * c + Ys * s)
        py = how[1] + dy - scale * (-Xs * s + Ys * c)
        ix, iy = np.round(px).astype(int), np.round(py).astype(int)
        ok = (ix >= 0) & (ix < grey.shape[1]) & (iy >= 0) & (iy < grey.shape[0])
        f1 = grey[iy[ok], ix[ok]].sum() / len(Xs)
        u, v = (gx - how[0] - dx) / scale, -(gy - how[1] - dy) / scale       # u = X c + Y s ; v = -X s + Y c
        x, y = u * c - v * s, u * s + v * c
        i, j = ((y - org[1]) / RES).astype(int), ((x - org[0]) / RES).astype(int)
        ok = (i >= 0) & (i < W.shape[0]) & (j >= 0) & (j < W.shape[1])
        f2 = W[i[ok], j[ok]].sum() / len(gx)
        return (f1, f2) if full else f1 + f2
    return score


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.optimize import minimize
    a, grey, fit, X, Y, W, org = load()
    how = np.array(fit["howland_px"])
    score = make_score(grey, how, X, Y, W, org)
    isl = (fit["px_per_nm"], fit["clockwise_deg"], 0.0, 0.0)
    res = dict(islands=dict(px_per_nm=isl[0], clockwise_deg=isl[1], waitt_ground_on_grey=round(score(isl, True)[0], 4), southern_grey_with_waitt_under_it=round(score(isl, True)[1], 4)))
    best = None
    for s0 in (4.6, 4.8, 5.0, 5.2):
        for r0 in (0.0, 1.0, 2.0):
            for d0 in ((0, 0), (6, 6), (-6, 6), (6, -6), (-6, -6)):
                m = minimize(lambda p: -score(p), (s0, r0) + d0, method="Nelder-Mead",
                             options=dict(initial_simplex=np.array([(s0, r0) + d0] * 5) + np.vstack([np.zeros(4), np.diag((0.15, 0.7, 4, 4))]), xatol=1e-3, fatol=1e-5, maxiter=600))
                if best is None or -m.fun > best[0]:
                    best = (-m.fun, m.x)
    p = best[1]
    f = score(p, True)
    res["outline_fit"] = dict(px_per_nm=round(float(p[0]), 3), clockwise_deg=round(float(p[1]), 2), shift_px=[round(float(p[2]), 1), round(float(p[3]), 1)],
                              waitt_ground_on_grey=round(f[0], 4), southern_grey_with_waitt_under_it=round(f[1], 4))
    prof = {}
    for sc in np.arange(4.5, 5.51, 0.05):
        b = None
        for r0 in (p[1] - 0.6, p[1], p[1] + 0.6):
            m = minimize(lambda q: -score((sc, q[0], q[1], q[2])), (r0, p[2], p[3]), method="Nelder-Mead",
                         options=dict(initial_simplex=np.array([(r0, p[2], p[3])] * 4) + np.vstack([np.zeros(3), np.diag((0.5, 4, 4))]), xatol=1e-3, fatol=1e-5, maxiter=400))
            b = max(b or 0, -m.fun)
        prof["%.2f" % sc] = round(float(b), 4)
    res["score_by_scale"] = prof
    # the other agent's placing of the same layer (R381), written in this script's terms
    th = np.radians(-23.0)
    # R381: x = 559.102 - 2.00615 s + 4.72586 b ; y = 458.382 - 4.74026 s - 2.00855 b, s toward 337, b toward 067
    u337, u067 = np.array([np.sin(np.radians(337)), np.cos(np.radians(337))]), np.array([np.sin(np.radians(67)), np.cos(np.radians(67))])
    A = np.array([[-2.00615, 4.72586], [-4.74026, -2.00855]]) @ np.vstack([u337, u067])     # pixels per nm east, north
    res["r381"] = dict(px_per_nm_east=round(float(np.hypot(*A[:, 0])), 3), px_per_nm_north=round(float(np.hypot(*A[:, 1])), 3),
                       howland_px=[559.102, 458.382])

    def r381(Xv, Yv):
        return 559.102 + A[0, 0] * Xv + A[0, 1] * Yv, 458.382 + A[1, 0] * Xv + A[1, 1] * Yv
    px, py = r381(X, Y)
    ix, iy = np.round(px).astype(int), np.round(py).astype(int)
    ok = (ix >= 0) & (ix < grey.shape[1]) & (iy >= 0) & (iy < grey.shape[0])
    res["r381"]["waitt_ground_on_grey"] = round(float(grey[iy[ok], ix[ok]].sum() / len(X)), 4)

    # checks without the Waitt data
    r_, g_, b_ = a[..., 0], a[..., 1], a[..., 2]
    tint = (r_ - g_)                                   # the protected area is shaded purple: red lifted over green
    row = tint[300:420, :].mean(0)                     # a band of rows across the shaded area, clear of the pictures
    col = tint[:, 600:700].mean(1)
    dr, dc = np.diff(np.convolve(row, np.ones(5) / 5, "same")), np.diff(np.convolve(col, np.ones(5) / 5, "same"))
    left = int(np.argmax(dr[250:400]) + 250)
    top = int(np.argmax(dc[150:300]) + 150)
    res["protected_area"] = dict(west_edge_px=left, north_edge_px=top, howland_px=[float(how[0]), float(how[1])],
                                 px_per_nm_if_west_edge_is_50_nm_west_of_howland=round(float((how[0] - left) / (50.0 + 0.5)), 3),
                                 px_per_nm_if_north_edge_is_50_nm_north_of_howland=round(float((how[1] - top) / (50.0 + 0.9)), 3),
                                 note="the island is about 0.5 nm wide and 1.8 nm long; the boundary is drawn about 50 nm from its shore")
    n = int(grey.sum())
    res["area"] = dict(grey_pixels=n, printed_on_chart_sq_nm=3610, px_per_nm_that_gives_it=round(float(np.sqrt(n / 3610.0)), 3),
                       sq_nm_at_island_scale=round(n / isl[0] ** 2), sq_nm_at_fitted_scale=round(n / p[0] ** 2))
    # the books: Nauticos gives 1,860 sq nm for its own three expeditions and 3,610 with the 2009 survey added, so
    # the 2009 survey added 1,750.  The raw records hold W sq nm of 2009 ground, so W - 1,750 of it was ground
    # Nauticos had covered, and the grey with no 2009 ground under it should come to 1,860 less that.
    th = np.radians(p[1])
    gy, gx = np.nonzero(grey)
    u, v = (gx - how[0] - p[2]) / p[0], -(gy - how[1] - p[3]) / p[0]
    x, y = u * np.cos(th) - v * np.sin(th), u * np.sin(th) + v * np.cos(th)
    i, j = ((y - org[1]) / RES).astype(int), ((x - org[0]) / RES).astype(int)
    ok = (i >= 0) & (i < W.shape[0]) & (j >= 0) & (j < W.shape[1])
    under = np.zeros(len(gx), bool)
    under[ok] = W[i[ok], j[ok]]
    waitt = float(W.sum() * RES ** 2)
    only = int((~under).sum())
    res["books"] = dict(waitt_ground_in_the_raw_records_sq_nm=round(waitt), nauticos_stated_sq_nm=1860, combined_stated_sq_nm=3610,
                        so_grey_with_no_2009_ground_under_it_should_be_sq_nm=round(1860 - (waitt - (3610 - 1860))),
                        it_is_at_the_fitted_scale_sq_nm=round(only / p[0] ** 2), it_would_be_at_the_island_scale_sq_nm=round(only / isl[0] ** 2),
                        note="the raster of 2009 ground is closed by 0.1 nm, which adds a little at the edges")
    json.dump(res, open(os.path.join(O, "chart_fit.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

    fig, ax = plt.subplots(1, 2, figsize=(15, 9))
    for k, (q, name) in enumerate(((isl, "placed by the island marks, %.3f px per nm" % isl[0]), (tuple(p), "placed by the outline, %.3f px per nm" % p[0]))):
        th = np.radians(q[1])
        px = how[0] + q[2] + q[0] * (X * np.cos(th) + Y * np.sin(th))
        py = how[1] + q[3] - q[0] * (-X * np.sin(th) + Y * np.cos(th))
        ax[k].imshow(a.astype(np.uint8))
        ax[k].plot(px[::7], py[::7], ",", color="red", alpha=0.25)
        ax[k].set_xlim(280, 700)
        ax[k].set_ylim(700, 250)
        ax[k].set_title("Waitt ground from the raw records (red) on the chart,\n" + name, fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "chart_fit.png"), dpi=80)


if __name__ == "__main__":
    main()
