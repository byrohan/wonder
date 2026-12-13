#!/usr/bin/env python3
"""A search order that does not depend on how the radio is read.

Section 76: how close "strength 5" puts the aircraft is the one number that moves the map most, and it is not
public.  This builds the map for ten readings (inside 20, 30, 40, 60, 87, 150 nm at the three strength-5
calls, no limit, and inside 20, 30, 40 nm at the 1928 GMT exchange only), cuts each into 10 nm blocks along the 157/337 line, and looks for the set of N blocks
whose worst case over the readings is best: the set that keeps the largest share of what the best N blocks
for each reading would have held.

    python3 plan.py        # out/plan.json, out/plan.csv, out/plan.png, out/where_radio_maps.npz   (about six minutes)
"""
import csv
import json
import os

import numpy as np

import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 8
# the limit at all three strength-5 calls, and (last three) at the 1928 GMT exchange only: the one time the aircraft
# is known to have heard the ship, which is what the 2020 field tests are reported to have measured
READINGS = ((20.0, "all"), (30.0, "all"), (40.0, "all"), (60.0, "all"), (87.0, "all"), (150.0, "all"), (None, "all"),
            (20.0, "1928"), (30.0, "1928"), (40.0, "1928"))
NAMES = [("inside %g nm" % r if r else "no limit") + ("" if w == "all" else " at 1928 only") for r, w in READINGS]
SIZES = (5, 10, 20, 40)


def maps():
    cache = os.path.join(O, "where_radio_maps.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        return [z["m%d" % i].astype(float) for i in range(len(READINGS))]
    arr = where.arrivals()
    E = where.field()
    un = unnoticed()
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    out = []
    for lim, which in READINGS:
        P = dict(where.BASE, **where.CONS["consolidated"])
        P["s5_window"] = None if lim is None else (0.0, lim, which)
        rng = np.random.default_rng(1937)
        g = np.zeros_like(fs)
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            g += where.run(P, a, E, seed=5000 + k)[0]
        post = g * un * (1 - fs)
        out.append(post / post.sum())
        print("map", lim, which)
    np.savez_compressed(cache, **{"m%d" % i: m.astype("float32") for i, m in enumerate(out)})
    return out


def robust(B, n, rounds=400, within=None):
    """B: readings x blocks.  The n blocks with the best worst-case share of each reading's own best n
    (optionally chosen only from the blocks listed in `within`)."""
    opt = np.sort(B, 1)[:, ::-1][:, :n].sum(1)
    w = np.ones(len(B)) / len(B)
    best = (-1.0, None, None)
    allowed = np.ones(B.shape[1], bool) if within is None else np.isin(np.arange(B.shape[1]), within)
    for it in range(rounds):
        score = np.where(allowed, (w[:, None] * B / opt[:, None]).sum(0), -1.0)
        pick = np.argsort(score)[::-1][:n]
        ratio = B[:, pick].sum(1) / opt
        if ratio.min() > best[0]:
            best = (float(ratio.min()), pick.copy(), w.copy())
        w = w * np.exp(-6.0 * (ratio - ratio.mean()))
        w /= w.sum()
    return best[0], best[1], best[2], opt


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    M = maps()
    bl = [where.blocks(m) for m in M]
    keys = sorted(set().union(*bl))
    B = np.array([[b.get(k, 0.0) for k in keys] for b in bl])
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    done = where.blocks(fs / fs.sum())
    cells = where.blocks(np.ones_like(fs))
    searched = np.array([done.get(k, 0.0) * fs.sum() / cells[k] for k in keys])        # mean share of each block already found-by-sonar

    def centre(k):
        a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
        e, n = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
        return e, n, where.HOWLAND[0] + n / 60, where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0])))

    res = dict(readings=NAMES, runs=RUNS, blocks_with_anything=len(keys), by_size={})
    i87 = NAMES.index("inside 87 nm")
    order = None
    for n in SIZES:
        worst, pick, w, opt = robust(B, n)
        own = [np.argsort(B[r])[::-1][:n] for r in range(len(B))]
        cross = np.array([[B[r, own[q]].sum() / opt[r] for r in range(len(B))] for q in range(len(B))])      # plan made for q, truth r
        inall = set(own[0]).intersection(*own[1:])
        res["by_size"]["%d blocks (%d sq nm)" % (n, 100 * n)] = dict(
            best_possible_share_by_reading={NAMES[r]: round(float(opt[r]), 3) for r in range(len(B))},
            robust_set=dict(worst_case_share_of_the_best=round(worst, 3),
                            share_held_by_reading={NAMES[r]: round(float(B[r, pick].sum()), 3) for r in range(len(B))},
                            share_of_the_best_by_reading={NAMES[r]: round(float(B[r, pick].sum() / opt[r]), 3) for r in range(len(B))}),
            a_plan_made_for_one_reading_worst_case_share_of_the_best={NAMES[q]: round(float(cross[q].min()), 3) for q in range(len(B))},
            blocks_in_every_readings_own_best=len(inall))
    # one nested order: the 40, then the best 20 of those, the best 10 of those, the best 5 of those
    tiers, inner = [], None
    for n in SIZES[::-1]:
        worst, pick, w, opt = robust(B, n, within=inner)
        inner = pick
        tiers.append((n, [int(i) for i in pick], worst))
    order = []
    mean_share = (B / B.sum(1, keepdims=True)).mean(0)
    for n, pick, worst in tiers[::-1]:
        new = [i for i in pick if i not in order]
        order += sorted(new, key=lambda i: -mean_share[i])
    res["nested_order_worst_case_share_of_the_best"] = {str(n): round(worst, 3) for n, _, worst in tiers[::-1]}
    # the nested order: how the first n of the 40 do against sets built for n alone
    rows = []
    cum = np.zeros(len(B))
    for j, i in enumerate(order, 1):
        e, n_, lat, lon = centre(keys[i])
        cum += B[:, i]
        rows.append(dict(rank=j, lat=round(lat, 3), lon=round(lon, 3), nm_from_howland=round(float(np.hypot(e, n_)), 1), bearing=int(round(np.degrees(np.arctan2(e, n_)) % 360)),
                         sonar_already_took_pct=round(100 * float(searched[i]), 0),
                         **{"pct " + NAMES[r]: round(100 * float(B[r, i]), 2) for r in range(len(B))},
                         cumulative_worst_pct=round(100 * float(cum.min()), 1), cumulative_at_87_pct=round(100 * float(cum[i87]), 1)))
    res["order"] = rows
    res["nested_order_share_held_by_reading"] = {str(n): {NAMES[r]: round(float(B[r, order[:n]].sum()), 3) for r in range(len(B))} for n in SIZES}
    made87 = np.argsort(B[i87])[::-1]
    res["the_order_made_for_87_nm_alone_share_held_by_reading"] = {str(n): {NAMES[r]: round(float(B[r, made87[:n]].sum()), 3) for r in range(len(B))} for n in SIZES}
    json.dump(res, open(os.path.join(O, "plan.json"), "w"), indent=1)
    with open(os.path.join(O, "plan.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(json.dumps({k: v for k, v in res.items() if k != "order"}, indent=1))
    for r in rows[:24]:
        print(r["rank"], r["lat"], r["lon"], r["nm_from_howland"], r["bearing"], r["sonar_already_took_pct"], [r["pct " + nme] for nme in NAMES], r["cumulative_worst_pct"], r["cumulative_at_87_pct"])
    fig, ax = plt.subplots(figsize=(8, 10.5))
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    ax.imshow(np.mean(M, 0), origin="lower", extent=[where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]], cmap="inferno")
    ax.contour(xc, yc, fs, levels=[0.3], colors="cyan", linewidths=0.6)
    for j, i in enumerate(order, 1):
        k = keys[i]
        cor = [(k[0] + da) * 10 * where.U337 + (k[1] + dc) * 10 * where.U067 for da, dc in ((0, 0), (1, 0), (1, 1), (0, 1), (0, 0))]
        ax.plot(*np.array(cor).T, color="w" if j <= 20 else "0.6", lw=1.0 if j <= 20 else 0.6)
        e, n_, _, _ = centre(k)
        ax.text(e, n_, str(j), color="w", fontsize=6, ha="center", va="center")
    ax.plot(0, 0, "c+", ms=10)
    ax.plot(*where.BAKER_XY, "cx", ms=8)
    ax.set_xlim(-90, 80)
    ax.set_ylim(-90, 130)
    ax.set_xlabel("nm east of Howland")
    ax.set_ylabel("nm north of Howland")
    ax.set_title("the order that holds under every reading of the radio (first 20 in white)\nbackground: mean of the seven maps; cyan: searched ground", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "plan.png"), dpi=80)


if __name__ == "__main__":
    main()
