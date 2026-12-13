#!/usr/bin/env python3
"""The frame on the searchers' own chart.

The Nauticos/Waitt coverage chart has a thin yellow rectangle drawn round the sonar mosaic.  The mosaic fills
its west side; its east side, which runs past Howland and Baker, is bare.  This measures the rectangle, puts
it on the map of section 75, and asks how much of what remains lies in the part of it that no survey has
covered, against the same amount of sea chosen freely from the map.  It then repeats that for the readings of
"strength 5" in section 76.

    python3 frame.py        # out/frame.json, out/frame.png   (about five minutes)
"""
import json
import os

import numpy as np

import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 8
LIMITS = ((20.0, "all"), (40.0, "all"), (60.0, "all"), (87.0, "all"), (None, "all"), (20.0, "1928"))


def yellow_frame():
    """Corners of the yellow rectangle in chart pixels (clockwise from the north-west one), and the two small squares."""
    from PIL import Image
    from scipy import ndimage as ndi
    if not os.path.exists(os.path.join(where.D, "chart.jpg")):
        where.chart_mask("outline", 0)                                        # fetches the chart on a first run
    a = np.array(Image.open(os.path.join(where.D, "chart.jpg")).convert("RGB")).astype(float)
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    yel = (r > 200) & (g > 200) & (b < 170) & (np.abs(r - g) < 40)
    lab, n = ndi.label(ndi.binary_dilation(yel, iterations=1))
    sl = ndi.find_objects(lab)
    keep = np.zeros_like(yel)
    squares = []
    for i, s in enumerate(sl, 1):
        m = (lab[s] == i)
        hgt, wid = s[0].stop - s[0].start, s[1].stop - s[1].start
        if 250 < s[1].start and s[1].stop < 700 and max(hgt, wid) > 100:        # the long pieces of the frame
            keep[s] |= m & yel[s]
        elif 12 <= hgt <= 20 and 12 <= wid <= 20 and 450 < s[1].start < 600:      # the small squares inside the mosaic
            squares.append([(s[1].start + s[1].stop - 1) / 2, (s[0].start + s[0].stop - 1) / 2, (wid + hgt) / 2 - 2])
    ys, xs = np.nonzero(keep)
    P = np.c_[xs, ys].astype(float)
    C = np.array([(296, 131), (539, 72), (670, 631), (431, 688)], float)          # a first guess by eye
    for _ in range(8):
        d = []
        for k in range(4):
            p, q = C[k], C[(k + 1) % 4]
            t = (q - p) / np.hypot(*(q - p))
            s_ = np.clip((P - p) @ t, 0, np.hypot(*(q - p)))
            d.append(np.hypot(*(P - (p + np.outer(s_, t))).T))
        d = np.array(d)
        side = d.argmin(0)
        ok = d.min(0) < 5
        L = []
        for k in range(4):
            pts = P[(side == k) & ok]
            c = pts.mean(0)
            L.append((c, np.linalg.svd(pts - c)[2][0], len(pts)))
        C = np.array([L[k - 1][0] + np.linalg.solve(np.array([L[k - 1][1], -L[k][1]]).T, L[k][0] - L[k - 1][0])[0] * L[k - 1][1] for k in range(4)])
    return C, squares, [int(l[2]) for l in L]


def line_azimuths():
    """Which way the sonar lines run in the mosaic, from the direction of its stripes (degrees from chart north)."""
    from PIL import Image
    from scipy import ndimage as ndi
    a = np.array(Image.open(os.path.join(where.D, "chart.jpg")).convert("RGB")).astype(float)
    grey = (np.ptp(a, 2) < 20) & (a.mean(2) > 45)
    lab, _ = ndi.label(grey)
    sz = np.bincount(lab.ravel())
    sz[0] = 0
    core = ndi.binary_erosion(lab == sz.argmax(), iterations=4)
    g = ndi.gaussian_filter(a.mean(2), 0.7)
    gx, gy = ndi.sobel(g, 1), ndi.sobel(g, 0)
    yy, xx = np.mgrid[:a.shape[0], :a.shape[1]]
    out = {}
    for name, m in (("north part of the mosaic (2002 and 2006)", core & (yy < 300)), ("its west fringe, where single lines end", core & (xx < 360)), ("south part (2009)", core & (yy > 440))):
        jxx, jyy, jxy = (gx * gx)[m].sum(), (gy * gy)[m].sum(), (gx * gy)[m].sum()
        th = 0.5 * np.arctan2(2 * jxy, jxx - jyy)
        out[name] = dict(lines_run_true_deg=round(float(np.degrees(np.arctan2(-np.sin(th), -np.cos(th))) % 180), 1),
                         coherence=round(float(np.hypot(jxx - jyy, 2 * jxy) / (jxx + jyy)), 2))
    return out


def to_nm(px, fit):
    s, th = fit["px_per_nm"], np.radians(fit["clockwise_deg"])
    u, v = (px[..., 0] - fit["howland_px"][0]) / s, -(px[..., 1] - fit["howland_px"][1]) / s
    return np.stack([u * np.cos(th) - v * np.sin(th), u * np.sin(th) + v * np.cos(th)], -1)


def inside(XX, YY, Q):
    m = np.ones(XX.shape, bool)
    for k in range(4):
        p, q = Q[k], Q[(k + 1) % 4]
        m &= ((q[0] - p[0]) * (YY - p[1]) - (q[1] - p[1]) * (XX - p[0])) <= 0     # clockwise corners, y up
    return m


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    C, squares, npts = yellow_frame()
    cov, fit = where.chart_mask("outline", 0)
    _, fit_i = where.chart_mask("islands", 0)
    z = np.load(os.path.join(O, "where_final_outline.npz"))
    prior, after, fs = z["prior"].astype(float), z["after"].astype(float), z["found_share"].astype(float)
    prior /= prior.sum()
    after /= after.sum()
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    cell = where.CELL ** 2
    res = dict(corners_px=np.round(C, 1).tolist(), pixels_on_each_side=npts)
    Q = to_nm(C, fit)
    sides = [float(np.hypot(*(Q[(k + 1) % 4] - Q[k]))) for k in range(4)]
    v = Q[2] - Q[1]
    az = float(np.degrees(np.arctan2(v[0], v[1])) % 180)
    v2 = Q[1] - Q[0]
    try:
        import datetime
        import ppigrf
        be, bn, _ = ppigrf.igrf(where.HOWLAND[1], where.HOWLAND[0], 0.3, datetime.datetime(1937, 7, 2))
        var = float(np.degrees(np.arctan2(be, bn)).ravel()[0])
    except Exception:
        var = 9.5                                                             # IGRF, Howland, July 1937
    ll = lambda p: [round(where.HOWLAND[0] + p[1] / 60, 3), round(where.HOWLAND[1] + p[0] / (60 * np.cos(np.radians(where.HOWLAND[0]))), 3)]
    res["frame"] = dict(
        long_side_nm=round(np.mean(sides[1::2]), 1), short_side_nm=round(np.mean(sides[0::2]), 1), sq_nm=round(np.mean(sides[1::2]) * np.mean(sides[0::2])),
        long_axis_true_deg=round(az, 1), short_axis_true_deg=round(float(np.degrees(np.arctan2(v2[0], v2[1])) % 180), 1),
        corners_lat_lon=[ll(p) for p in Q], corners_nm_east_north_of_howland=np.round(Q, 1).tolist(),
        at_the_island_scale=dict(long_side_nm=round(np.mean(sides[1::2]) * fit["px_per_nm"] / fit_i["px_per_nm"], 1), short_side_nm=round(np.mean(sides[0::2]) * fit["px_per_nm"] / fit_i["px_per_nm"], 1)),
        compass_variation_1937_deg_east=round(var, 2), the_157_337_line_if_read_off_a_compass_true_deg=round(157 + var, 1),
        howland_inside_by_nm=round(float(min(abs((Q[(k + 1) % 4] - Q[k])[0] * -Q[k][1] - (Q[(k + 1) % 4] - Q[k])[1] * -Q[k][0]) / sides[k] for k in range(4))), 1))
    res["small_squares"] = [dict(centre_lat_lon=ll(to_nm(np.array(s[:2]), fit)), side_nm=round(s[2] / fit["px_per_nm"], 1)) for s in squares]
    res["sonar_lines"] = line_azimuths()
    F = inside(XX, YY, Q)
    bare = F * (1 - cov)                                                       # share of each cell inside the frame and off the mosaic
    area_bare = float(bare.sum() * cell)
    o = np.sort(after.ravel())[::-1]
    n_same = int(round(area_bare / cell))
    parts = {"north of 60 nm": YY > 60, "20 to 60 nm north": (YY > 20) & (YY <= 60), "20 nm south to 20 nm north (round Howland)": (YY > -20) & (YY <= 20), "south of 20 nm south": YY <= -20}
    res["on_the_map"] = dict(
        frame_sq_nm_on_the_grid=round(float(F.sum() * cell)), mosaic_inside_the_frame_sq_nm=round(float((F * cov).sum() * cell)), bare_inside_the_frame_sq_nm=round(area_bare),
        share_of_the_map_before_any_sonar_inside_the_frame=round(float(prior[F].sum()), 3),
        share_of_what_remains_inside_the_frame=round(float(after[F].sum()), 3),
        share_of_what_remains_on_the_bare_part=round(float((after * bare).sum()), 3),
        share_of_what_remains_outside_the_frame=round(float(after[~F].sum()), 3),
        the_same_sq_nm_chosen_freely_holds=round(float(o[:n_same].sum()), 3),
        bare_part_by_latitude={k: dict(sq_nm=round(float((bare * m).sum() * cell)), share=round(float((after * bare * m).sum()), 3)) for k, m in parts.items()})
    print(json.dumps(res, indent=1))
    # the readings of strength 5
    arr = where.arrivals()
    E = where.field()
    un = unnoticed()
    rr = {}
    for lim, which in LIMITS:
        P = dict(where.BASE, **where.CONS["consolidated"])
        P["s5_window"] = None if lim is None else (0.0, lim, which)
        rng = np.random.default_rng(1937)
        g = np.zeros_like(fs)
        for k in range(RUNS):
            a = {s: rng.choice(v_, len(v_)) + rng.normal(0, 1.0, len(v_)) for s, v_ in arr.items()}
            g += where.run(P, a, E, seed=5000 + k)[0]
        post = g * un * (1 - fs)
        post /= post.sum()
        name = "no limit" if lim is None else "within %g nm" % lim + ("" if which == "all" else " at 1928 only")
        oo = np.sort(post.ravel())[::-1]
        rr[name] = dict(share_of_what_remains_on_the_bare_part=round(float((post * bare).sum()), 3), the_same_sq_nm_chosen_freely_holds=round(float(oo[:n_same].sum()), 3),
                        share_outside_the_frame=round(float(post[~F].sum()), 3),
                        bare_part_round_howland=round(float((post * bare * parts["20 nm south to 20 nm north (round Howland)"]).sum()), 3),
                        bare_part_20_to_60_nm_north=round(float((post * bare * parts["20 to 60 nm north"]).sum()), 3))
        print(name, rr[name])
    res["by_reading_of_strength_5"] = rr
    json.dump(res, open(os.path.join(O, "frame.json"), "w"), indent=1)
    fig, ax = plt.subplots(figsize=(7.5, 10))
    ax.imshow(after, origin="lower", extent=[where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]], cmap="inferno")
    ax.contour(xc, yc, cov, levels=[0.5], colors="cyan", linewidths=0.6)
    ax.plot(*np.r_[Q, Q[:1]].T, color="yellow", lw=1.4)
    ax.plot(0, 0, "w+", ms=10)
    ax.plot(*where.BAKER_XY, "wx", ms=8)
    ax.set_xlim(-100, 70)
    ax.set_ylim(-110, 130)
    ax.set_xlabel("nm east of Howland")
    ax.set_ylabel("nm north of Howland")
    ax.set_title("what remains (section 75), the mosaic (cyan) and the frame drawn on the chart (yellow)", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "frame.png"), dpi=80)


if __name__ == "__main__":
    main()
