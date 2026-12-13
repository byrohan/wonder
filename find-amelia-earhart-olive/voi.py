#!/usr/bin/env python3
"""Which unknown is worth most to settle?

Four things nobody outside the search firms knows move this map: how close "strength 5" was (section 76), whether
the wind was allowed for on the line (81), whether the aircraft turned back and forth or ran one way (81), and
where the 2023 survey with no public outline lay (67).  For each, this compares two searchers with the same
2,000 or 4,000 sq nm to spend: one who must plan without the answer (the best blocks for the mixture of the
possible answers) and one who is told it first (the best blocks for that answer).  The difference in the chance
of holding the aircraft is what the answer is worth.

    python3 voi.py        # out/voi.json   (about three minutes; needs the caches of plan.py and plan_all.py)
"""
import json
import os

import numpy as np

import plan
import plan_all
import where
import where_seen
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 4
SIZES = (20, 40)
PD = 0.9


def drift_maps(fs, un):
    cache = os.path.join(O, "voi_maps.npz")
    drifts = (0.0, -4.0, -7.0, -10.0, -14.0)
    if os.path.exists(cache):
        z = np.load(cache)
        return {d: z["m%d" % i].astype(float) for i, d in enumerate(drifts)}
    arr = where.arrivals()
    E = where.field()
    out = {}
    for dr in drifts:
        P = dict(where.BASE, **where.CONS["consolidated"])
        P["drift_mean"] = dr
        rng = np.random.default_rng(1937)
        g = 0.0
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            g = g + where.run(P, a, E, seed=9000 + k)[0]
        m = g * un * (1 - fs)
        out[dr] = m / m.sum()
    np.savez_compressed(cache, **{"m%d" % i: out[d].astype("float32") for i, d in enumerate(drifts)})
    return out


def worth(levels, weights):
    """levels: list of maps (each sums to one), weights: chance of each.  Returns per size the chance of holding the aircraft
    without the answer, with it, and per level."""
    w = np.array(weights, float)
    w /= w.sum()
    bl = [where.blocks(m) for m in levels]
    keys = sorted(set().union(*bl))
    B = np.array([[b.get(k, 0.0) for k in keys] for b in bl])
    out = {}
    for n in SIZES:
        mix = (w[:, None] * B).sum(0)
        pick = np.argsort(mix)[::-1][:n]
        blind = B[:, pick].sum(1)
        told = np.sort(B, 1)[:, ::-1][:, :n].sum(1)
        out["%d sq nm" % (100 * n)] = dict(without_the_answer=round(float((w * blind).sum()), 3), with_it=round(float((w * told).sum()), 3),
                                           worth_points=round(100 * float((w * (told - blind)).sum()), 1),
                                           most_it_could_be_worth_points=round(100 * float((told - blind).max()), 1),
                                           by_answer=[[round(float(a), 3), round(float(b), 3)] for a, b in zip(blind, told)])
    return out


def main():
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    un = unnoticed()
    res = {}
    radio = plan.maps()
    res["how close strength 5 was (ten readings, equal chances)"] = dict(answers=plan.NAMES, **worth(radio, np.ones(len(radio))))
    D = drift_maps(fs, un)
    names = ["%g kt left out" % -d for d in D]
    res["how much of the wind was left out on the line (0, 4, 7, 10, 14 kt, equal chances)"] = dict(answers=names, **worth(list(D.values()), np.ones(len(D))))
    res["the same, most likely allowed for (chances 60, 15, 10, 7.5, 7.5%)"] = dict(answers=names, **worth(list(D.values()), (0.6, 0.15, 0.1, 0.075, 0.075)))
    mm = plan_all.model_maps()
    norm = lambda m: m / m.sum()
    base = radio[plan.NAMES.index("inside 87 nm")]
    ev = json.load(open(os.path.join(O, "evidence.json")))["ways"]
    pats = ["one way south, no turning back", "one way north, no turning back"]
    wts = [1.0] + [ev[p]["all_together_against_the_map_as_it_stands"] for p in pats]
    res["back and forth, or one way (chances as the record weighs them, section 81)"] = dict(
        answers=["back and forth"] + pats, chances=[round(x / sum(wts), 3) for x in wts], **worth([base] + [norm(mm[p] * un * (1 - fs)) for p in pats], wts))
    # the 2023 survey: a sample of its possible rectangles; the chance of each is the chance it found nothing there
    xe, ye = where.X_EDGES, where.Y_EDGES
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    R = where_seen.rects(xe, ye)
    R = R[np.random.default_rng(67).choice(len(R), 400, replace=False)]
    for label, m0 in (("where the 2023 survey lay, if the wind was allowed for", base), ("where the 2023 survey lay, if the whole wind was left out", D[-14.0])):
        lv, wt = [], []
        for x0, x1, y0, y1 in R:
            r = (XX >= x0) & (XX < x1) & (YY >= y0) & (YY < y1)
            m = m0 * (1 - PD * r)
            wt.append(m.sum())
            lv.append(m / m.sum())
        res[label + " (400 of its possible rectangles)"] = {k: {kk: vv for kk, vv in v.items() if kk != "by_answer"} for k, v in worth(lv, wt).items()}
    json.dump(res, open(os.path.join(O, "voi.json"), "w"), indent=1)
    for k, v in res.items():
        print(k)
        for s in ("2000 sq nm", "4000 sq nm"):
            print("   ", s, {kk: vv for kk, vv in v[s].items() if kk != "by_answer"})


if __name__ == "__main__":
    main()
