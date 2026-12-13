#!/usr/bin/env python3
"""Back and forth, or one way down the line?  The second sea ending.

voi.py: of the things not known, the one worth most to a searcher is whether the aircraft turned back and forth
on the 157/337 line or ran one way.  evidence.py: at the map's reading of the radio (strength 5 inside 87 nm) the
record counts 3 or 4 to 1 against a one-way run south and 50 to 1 against one north.  A one-way run covers 130 nm
in the hour between the strength-5 calls, so that count must depend on how far strength 5 reached.  This works it
out for each reading, and draws the map a one-way run south would leave.

    python3 oneway.py        # out/oneway.json, out/oneway.png   (about eight minutes)
"""
import json
import os

import numpy as np

import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 4
READINGS = (20.0, 40.0, 60.0, 87.0, 120.0, 150.0, None)
WAYS = {"back and forth": {}, "one way south": dict(reversals=False, first_north=0.0), "one way north": dict(reversals=False, first_north=1.0)}


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    arr = where.arrivals()
    E = where.field()
    un = unnoticed()
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    xe, ye = where.X_EDGES, where.Y_EDGES
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    al, ac = where.to_line(XX, YY)
    res, maps = {}, {}
    for lim in READINGS:
        rn = "no limit" if lim is None else "inside %g nm" % lim
        res[rn] = {}
        for way, ch in WAYS.items():
            P = dict(where.BASE, **where.CONS["consolidated"])
            P.update(ch)
            P["s5_window"] = None if lim is None else (0.0, lim, "all")
            rng = np.random.default_rng(1937)
            g, fit, ins = 0.0, [], []
            for k in range(RUNS):
                a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
                out = where.run(P, a, E, seed=9000 + k)
                w = np.mean([v["mean_weight"] for kk, v in out[1].items() if not kk.startswith("_")])
                g = g + out[0] * w
                fit.append(w)
                ins.append(np.mean([v["share_inside_map"] for kk, v in out[1].items() if not kk.startswith("_")]))
            g = g / g.sum()
            unn = float((g * un).sum())
            miss = float((g * un * (1 - fs)).sum() / (g * un).sum())
            post = g * un * (1 - fs)
            post /= post.sum()
            o = np.sort(post.ravel())[::-1]
            cum = np.cumsum(post.sum(1))                       # by row: not used for the line; use along-line quantiles instead
            idx = np.argsort(al.ravel())
            ca = np.cumsum(post.ravel()[idx])
            q = [float(al.ravel()[idx][np.searchsorted(ca, x)]) for x in (0.1, 0.5, 0.9)]
            bl = where.blocks(post)
            tops = []
            for k in sorted(bl, key=bl.get, reverse=True)[:4]:
                a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
                e, n_ = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
                tops.append(dict(lat=round(float(where.HOWLAND[0] + n_ / 60), 3), lon=round(float(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0])))), 3),
                                 nm_from_howland=round(float(np.hypot(e, n_)), 1), bearing=int(round(np.degrees(np.arctan2(e, n_)) % 360)), share_pct=round(100 * bl[k], 2)))
            res[rn][way] = dict(flights_passing_every_test=float(np.mean(fit)), ending_inside_the_grid=round(float(np.mean(ins)), 3), chance_unnoticed=round(unn, 3), chance_the_sonar_missed_it=round(miss, 3),
                                all_together=float(np.mean(fit)) * unn * miss, sq_nm_holding_half=int((np.searchsorted(np.cumsum(o), 0.5) + 1) * where.CELL ** 2),
                                nm_up_the_line_10_50_90=[round(x) for x in q], first_blocks=tops)
            maps[(rn, way)] = post
            print(rn, way, res[rn][way], flush=True)
        ref = res[rn]["back and forth"]
        for way in WAYS:
            v = res[rn][way]
            v["tests_against_back_and_forth"] = round(v["flights_passing_every_test"] / ref["flights_passing_every_test"], 3)
            v["all_together_against_back_and_forth"] = round(v["all_together"] / ref["all_together"], 3)
        tot = sum(res[rn][w]["all_together"] for w in WAYS)
        for way in WAYS:
            res[rn][way]["chance_if_the_three_were_equally_likely_beforehand"] = round(res[rn][way]["all_together"] / tot, 3)
            res[rn][way]["flights_passing_every_test"] = round(res[rn][way]["flights_passing_every_test"], 5)
            res[rn][way]["all_together"] = round(res[rn][way]["all_together"], 5)
    def clean(x):                                              # no flight passes at the closest readings: write null, not NaN
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return None if isinstance(x, float) and np.isnan(x) else x
    json.dump(clean(dict(runs=RUNS, readings=res)), open(os.path.join(O, "oneway.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 3, figsize=(17, 8.5))
    for a, key in zip(ax, (("inside 87 nm", "back and forth"), ("inside 87 nm", "one way south"), ("no limit", "one way south"))):
        a.imshow(maps[key], origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], cmap="inferno")
        a.contour(xc, yc, fs, levels=[0.3], colors="cyan", linewidths=0.6)
        a.plot(0, 0, "w+", ms=9)
        a.plot(*where.BAKER_XY, "wx", ms=7)
        a.set_xlim(-110, 130)
        a.set_ylim(-260, 140)
        a.set_title("what remains: %s, strength 5 %s\n(cyan: searched ground)" % (key[1], key[0]), fontsize=9)
        a.set_xlabel("nm east of Howland")
    ax[0].set_ylabel("nm north of Howland")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "oneway.png"), dpi=80)
    for rn in res:
        print(rn, {w: (res[rn][w]["tests_against_back_and_forth"], res[rn][w]["all_together_against_back_and_forth"], res[rn][w]["chance_if_the_three_were_equally_likely_beforehand"], res[rn][w]["nm_up_the_line_10_50_90"], res[rn][w]["ending_inside_the_grid"]) for w in WAYS})


if __name__ == "__main__":
    main()
