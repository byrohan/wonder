#!/usr/bin/env python3
"""The open flank: the wind not allowed for, and the one survey that looked there.

Section 80: three assumptions would take the aircraft off the map.  evidence.py shows the tests reject one
(one way north), count 3 to 1 against another (one way south) and do not count against the third: 157/337
flown as a heading, the aircraft drifting west-south-west with the wind while it ran up and down the line.
That drift carries it west of everything Nauticos and Waitt covered.  The only survey out there is the one
with no public outline (Deep Sea Vision, late 2023, 3,930 sq nm holding its target 87 nm west).  For each
amount of drift this gives where the map goes and how much of it each possible rectangle of that survey holds.

    python3 flank.py        # out/flank.json, out/flank.png   (about three minutes)
"""
import json
import os

import numpy as np

import where
import where_seen
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 4
DRIFTS = (0.0, -4.0, -7.0, -10.0, -14.0)        # kt across the line toward 067; -14 is the whole wind
PD = 0.9


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    arr = where.arrivals()
    E = where.field()
    un = unnoticed()
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    cov, _ = where.chart_mask("outline", 0)
    xe, ye = where.X_EDGES, where.Y_EDGES
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    al, ac = where.to_line(XX, YY)
    R = where_seen.rects(xe, ye)
    i0, i1 = np.searchsorted(xe, R[:, 0]), np.searchsorted(xe, R[:, 1])
    j0, j1 = np.searchsorted(ye, R[:, 2]), np.searchsorted(ye, R[:, 3])
    west40 = R[:, 1] <= -40.0                       # rectangles wholly 40 nm or more west of Howland
    # the western edge of the charted ground, by row
    edge = np.array([xc[np.argmax(row > 0.5)] if (row > 0.5).any() else np.nan for row in cov])
    beyond = XX < np.where(np.isnan(edge), -1e9, edge)[:, None]
    res, maps = {}, {}
    ves = [(v["when"][:10], (v["lon"] - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0])), (v["lat"] - where.HOWLAND[0]) * 60)
           for v in json.load(open(os.path.join(O, "ships.json")))["vessels"]]
    for dr in DRIFTS:
        P = dict(where.BASE, **where.CONS["consolidated"])
        P["drift_mean"] = dr
        rng = np.random.default_rng(1937)
        g, fit = 0.0, []
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            out = where.run(P, a, E, seed=9000 + k)
            g = g + out[0]
            fit.append(np.mean([v["mean_weight"] for kk, v in out[1].items() if not kk.startswith("_")]))
        prior = g * un
        prior /= prior.sum()
        post = prior * (1 - fs)
        missed = float(post.sum())
        post /= post.sum()
        cs = np.pad(np.cumsum(np.cumsum(post, 0), 1), ((1, 0), (1, 0)))
        share = cs[j1, i1] - cs[j0, i1] - cs[j1, i0] + cs[j0, i0]
        b = int(np.argmax(share))
        o = np.sort(post.ravel())[::-1]
        bl = where.blocks(post)
        tops = []
        for k in sorted(bl, key=bl.get, reverse=True)[:5]:
            a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
            e, n_ = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
            tops.append(dict(lat=round(float(where.HOWLAND[0] + n_ / 60), 3), lon=round(float(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0])))), 3),
                             nm_from_howland=round(float(np.hypot(e, n_)), 1), bearing=int(round(np.degrees(np.arctan2(e, n_)) % 360)), share_pct=round(100 * bl[k], 2)))
        name = "no drift" if dr == 0 else "%g kt to the west-south-west" % -dr
        maps[name] = post
        res[name] = dict(
            flights_passing_every_test=round(float(np.mean(fit)), 5),
            chance_the_sonar_of_2002_to_2017_missed_it=round(missed, 3),
            what_remains=dict(west_of_the_charted_ground=round(float(post[beyond & (YY > -60) & (YY < 110)].sum()), 3), west_of_the_line_by_40_nm_or_more=round(float(post[ac <= -40].sum()), 3),
                              east_of_the_line=round(float(post[ac > 0].sum()), 3), sq_nm_holding_half=int((np.searchsorted(np.cumsum(o), 0.5) + 1) * where.CELL ** 2)),
            the_2023_survey_rectangles=dict(n=int(len(R)), share_held=dict(least=round(float(share.min()), 3), median=round(float(np.median(share)), 3), ninety_fifth=round(float(np.quantile(share, 0.95)), 3), most=round(float(share.max()), 3)),
                                            wholly_40_nm_or_more_west=dict(n=int(west40.sum()), median=round(float(np.median(share[west40])), 3), most=round(float(share[west40].max()), 3)),
                                            the_rectangle_holding_most=dict(west_to_east_nm=[float(R[b, 0]), float(R[b, 1])], south_to_north_nm=[float(R[b, 2]), round(float(R[b, 3]), 1)]),
                                            chance_it_would_have_found_the_aircraft=dict(median=round(PD * float(np.median(share)), 3), most=round(PD * float(share.max()), 3))),
            share_within_10_nm_of_each_vessel_seen_from_orbit={w: round(float(post[np.hypot(XX - e_, YY - n_) <= 10].sum()), 4) for w, e_, n_ in ves},
            share_within_22_nm_of_each_vessel_1500_sq_nm={w: round(float(post[np.hypot(XX - e_, YY - n_) <= 21.85].sum()), 4) for w, e_, n_ in ves},
            the_best_1500_sq_nm_holds=round(float(o[:375].sum()), 3),
            rank_of_the_cell_under_each_vessel={w: int((post > post[np.argmin(np.abs(yc - n_)), np.argmin(np.abs(xc - e_))]).sum() + 1) for w, e_, n_ in ves},
            first_blocks=tops)
        print(name, json.dumps(res[name]), flush=True)
    ref = res["no drift"]["flights_passing_every_test"]
    for v in res.values():
        v["tests_against_no_drift"] = round(v["flights_passing_every_test"] / ref, 2)
    json.dump(dict(runs=RUNS, drifts=res), open(os.path.join(O, "flank.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 3, figsize=(17, 7.5))
    for a, name in zip(ax, ("no drift", "7 kt to the west-south-west", "14 kt to the west-south-west")):
        a.imshow(maps[name], origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], cmap="inferno")
        a.contour(xc, yc, cov, levels=[0.5], colors="cyan", linewidths=0.6)
        a.plot(0, 0, "w+", ms=9)
        a.plot(*where.BAKER_XY, "wx", ms=7)
        a.plot(-87, 0, "o", mfc="none", mec="lime", ms=8)
        for w, e_, n_ in ves:
            a.plot(e_, n_, "^", mfc="none", mec="w", ms=7)
        a.set_xlim(-140, 70)
        a.set_ylim(-110, 140)
        a.set_title("what remains: %s\n(cyan: charted sonar; green ring: the 2023 target; triangles: vessels seen from orbit)" % name, fontsize=9)
        a.set_xlabel("nm east of Howland")
    ax[0].set_ylabel("nm north of Howland")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "flank.png"), dpi=80)


if __name__ == "__main__":
    main()
