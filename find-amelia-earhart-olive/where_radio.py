#!/usr/bin/env python3
"""How far out was the aircraft at the strength-5 calls, and what does each answer do to the map?

The map takes "strength 5" to mean within 87 nm (100 statute miles) of Howland at 1912, 1928 and 2013 GMT
(section 54).  In December 2026 Nauticos, announcing a fourth expedition, put it more tightly: its radio
tests place the aircraft "just out of visual range" of the Itasca at 0800 ship's time (1930 GMT).  No
distance is given.  This runs the consolidated map with the limit at 20, 30, 40, 60, 87 and 150 nm and with
no limit, on the chart as placed in section 75, and reports where the remaining probability goes.

    python3 where_radio.py        # out/where_radio.json, out/where_radio.png   (about ten minutes)
"""
import json
import os

import numpy as np

import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 8
LIMITS = ((20.0, "all"), (30.0, "all"), (40.0, "all"), (60.0, "all"), (87.0, "all"), (150.0, "all"), (None, "all"),
          (20.0, "1928"), (30.0, "1928"), (40.0, "1928"))      # the last three: the limit at the 1928 GMT call only, the rest unlimited


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    arr = where.arrivals()
    E = where.field()
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    al, ac = where.to_line(XX, YY)
    d = np.hypot(XX, YY)
    un = unnoticed()
    res, maps = {}, {}
    for lim, which in LIMITS:
        P = dict(where.BASE, **where.CONS["consolidated"])
        P["s5_window"] = None if lim is None else (0.0, lim, which)
        rng = np.random.default_rng(1937)
        g = np.zeros_like(fs)
        fit = 0.0
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            out = where.run(P, a, E, seed=5000 + k)
            g += out[0]
            fit += float(np.mean([v["mean_weight"] for v in out[1].values() if isinstance(v, dict) and "mean_weight" in v])) / RUNS
        prior = g * un
        prior /= prior.sum()
        post = prior * (1 - fs)
        found = 1 - post.sum()
        post /= post.sum()
        bl = where.blocks(post)
        keys = sorted(bl, key=bl.get, reverse=True)
        o = np.sort(post.ravel())[::-1]
        top = []
        for k in keys[:5]:
            a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
            e, nn = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
            top.append(dict(lat=round(where.HOWLAND[0] + nn / 60, 3), lon=round(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0]))), 3), share_pct=round(100 * bl[k], 2)))
        name = "no limit" if lim is None else "within %g nm" % lim + ("" if which == "all" else " at 1928 only")
        maps[name] = post
        res[name] = dict(
            mean_weight_of_a_flight=round(fit, 5),      # how many simulated flights survive every test under this reading
            chance_sonar_would_have_found_it=round(float(found), 3),
            sq_nm_holding_half=int((np.searchsorted(np.cumsum(o), 0.5) + 1) * where.CELL ** 2),
            what_remains=dict(within_30_nm_of_howland=round(float(post[d <= 30].sum()), 3), from_30_to_60_nm=round(float(post[(d > 30) & (d <= 60)].sum()), 3),
                              beyond_60_nm=round(float(post[d > 60].sum()), 3), east_of_the_line_through_howland=round(float(post[ac > 0].sum()), 3),
                              north_west_rim_60_to_100_nm_up_the_line=round(float(post[(al >= 60) & (al <= 100) & (np.abs(ac) <= 30)].sum()), 3),
                              round_baker_within_15_nm=round(float(post[np.hypot(XX - where.BAKER_XY[0], YY - where.BAKER_XY[1]) <= 15].sum()), 3)),
            first_blocks=top)
        print(name, fit, res[name]["chance_sonar_would_have_found_it"], res[name]["sq_nm_holding_half"], res[name]["what_remains"], top[0])
    ref = res["no limit"]["mean_weight_of_a_flight"]
    for v in res.values():
        v["flights_kept_against_no_limit"] = round(v["mean_weight_of_a_flight"] / ref, 3)
    json.dump(dict(runs=RUNS, limits=res), open(os.path.join(O, "where_radio.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 4, figsize=(22, 6.5))
    ext = [where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]]
    for a, name in zip(ax, ("within 20 nm", "within 40 nm", "within 87 nm", "no limit")):
        a.imshow(maps[name], origin="lower", extent=ext, cmap="inferno")
        a.contour(xc, yc, fs, levels=[0.3], colors="cyan", linewidths=0.6)
        a.plot(0, 0, "w+", ms=9)
        a.plot(*where.BAKER_XY, "wx", ms=7)
        a.set_xlim(-110, 90)
        a.set_ylim(-130, 150)
        a.set_title("what remains if strength 5 means %s\n(cyan: searched ground, section 75)" % name, fontsize=10)
        a.set_xlabel("nm east of Howland")
    ax[0].set_ylabel("nm north of Howland")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "where_radio.png"), dpi=80)


if __name__ == "__main__":
    main()
