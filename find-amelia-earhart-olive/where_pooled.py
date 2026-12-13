#!/usr/bin/env python3
"""The consolidated map of section 58 again, with two faults mended.

1. Order.  Section 58 ranked its ten-mile blocks from one run of 240,000 simulated flights. Slate (R298)
   repeated that run 256 times and found the published order was mostly chance: the shortlist stood, the
   order did not. Here the map is the mean of 64 runs (15 million flights) and every block carries the
   spread of its share across the runs and how often it made the top five and the top twenty.

2. What the sonar saw.  Sections 53 to 58 took coverage from the grey of a published chart and gave all of
   it one chance of detection, 0.9. The Waitt half of that survey is now measured (sections 59 and 60):
   which seabed holds side-scan data, and which of it was ever held at a good range. Here

     Waitt data held at a good range by some pass             0.9
     Waitt data seen only under the vehicle or at the edge    0.4   (0 and 0.7 as variants)
     Waitt data with no raw track listed (geometry unknown)   0.8
     grey of the chart without Waitt data (Nauticos)          0.9   (no public data to measure)

3. The watchers.  The Itasca lay off Howland with her crew looking for an aircraft, and there were men on the
   island. Nobody saw or heard one. The maps so far let the aircraft come down within sight of them. Here
   an ending within 5 nm of Howland is taken to have been noticed 9 times in 10, falling to never at 12 nm
   (a guess, with 0 and a wider 8 to 20 nm as variants).

Writes out/where_pooled.json, out/where_pooled.csv (the top 40 blocks) and out/where_pooled.png.
"""
import csv
import json
import os

import numpy as np

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
K = 64
PD_GOOD, PD_POOR, PD_UNKNOWN, PD_CHART = 0.9, 0.4, 0.8, 0.9
WATCH = (0.9, 5.0, 12.0)   # chance an ending is noticed from the ship or the island: this inside the first distance (nm), none beyond the second


def unnoticed(watch=WATCH):
    """Per cell, the chance that an aircraft coming down there was not noticed from the Itasca or Howland."""
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    d = np.hypot(*np.meshgrid(xc, yc))
    p, r0, r1 = watch
    return 1.0 - p * np.clip((r1 - d) / (r1 - r0), 0.0, 1.0)


def found_share(grey, z, pd_poor=PD_POOR, pd_chart=PD_CHART):
    """Chance per cell that the surveys would have found an aircraft lying in it."""
    data, good, none = z["data"], z["good"], z["none"]
    poor = np.clip(data - good - none, 0, 1)
    rest = np.clip(grey - data, 0, 1)                      # grey with no Waitt data: Nauticos
    return np.clip(good * PD_GOOD + poor * pd_poor + none * PD_UNKNOWN + rest * pd_chart, 0, 1)


def main():
    arr = where.arrivals()
    E = where.field()
    P = dict(where.BASE, **where.CONS["consolidated"])
    grey, _ = where.chart_mask(P["registration"], P["erode"])
    z = np.load(os.path.join(O, "waitt_lines.npz"))
    layers = {"chart grey at 0.9 (section 58)": grey * 0.9,
              "measured": found_share(grey, z),
              "measured, poorly seen strips count as unseen": found_share(grey, z, pd_poor=0.0),
              "measured, poorly seen strips at 0.7": found_share(grey, z, pd_poor=0.7),
              "measured, Nauticos part at 0.7": found_share(grey, z, pd_chart=0.7)}
    cache = os.path.join(H, "data", "where_pooled_runs.npz")
    if os.path.exists(cache):
        priors = np.load(cache)["priors"].astype(float)
    else:
        rng = np.random.default_rng(1937)
        priors = []
        for k in range(K):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}     # the arrivals drawn afresh
            priors.append(where.run(P, a, E, seed=5000 + k)[0])
        priors = np.array(priors)
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        np.savez_compressed(cache, priors=priors.astype(np.float32))
    raw_prior = priors.mean(0)
    res_watch = {}
    for name, wt in (("nobody watching (as section 58)", (0.0, 5.0, 12.0)), ("watchers", WATCH), ("watchers reaching 8 to 20 nm", (0.9, 8.0, 20.0))):
        q = raw_prior * unnoticed(wt)
        post_, s_ = where.summarise(q / q.sum(), np.clip(found_share(grey, z) / 0.9, 0, 1), 0.9)
        res_watch[name] = dict(share_of_endings_ruled_out=round(float(1 - q.sum() / raw_prior.sum()), 4),
                               chance_sonar_would_have_found_it=s_["chance_sonar_would_have_found_it"], sq_nm_holding_half=s_["sq_nm_holding_half"],
                               share_within_12nm_of_howland=round(float(post_[np.hypot(*np.meshgrid((where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2,
                                                                                                 (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2)) < 12].sum()), 4))
        print("%-34s rules out %.3f of endings | sonar %.3f | half in %d sq nm | within 12 nm of Howland after all: %.3f" % (
            name, res_watch[name]["share_of_endings_ruled_out"], s_["chance_sonar_would_have_found_it"], s_["sq_nm_holding_half"],
            res_watch[name]["share_within_12nm_of_howland"]))
    un = unnoticed()
    priors = priors * un
    priors /= priors.sum((1, 2), keepdims=True)
    prior = raw_prior * un
    prior /= prior.sum()
    res = dict(runs=K, flights=int(K * sum(len(v) for v in arr.values())), watchers=res_watch, detection=dict(good=PD_GOOD, poor=PD_POOR, unknown=PD_UNKNOWN, chart=PD_CHART), layers={})
    for name, f in layers.items():
        post, s = where.summarise(prior, np.clip(f / 0.9, 0, 1), 0.9)
        res["layers"][name] = dict(chance_sonar_would_have_found_it=s["chance_sonar_would_have_found_it"], sq_nm_holding_half=s["sq_nm_holding_half"],
                                   sq_nm_holding_90pct=s["sq_nm_holding_90pct"])
        print("%-48s found %.3f  half in %5d sq nm" % (name, s["chance_sonar_would_have_found_it"], s["sq_nm_holding_half"]))
    f = layers["measured"]
    post = prior * (1 - f)
    post /= post.sum()
    # where the remaining chance inside the Waitt footprint sits
    data, good, none = z["data"], z["good"], z["none"]
    poor = np.clip(data - good - none, 0, 1)
    tot = (prior * (1 - f)).sum()
    cell = where.CELL ** 2
    kinds = {"Waitt, held at a good range": (prior * good * (1 - PD_GOOD)).sum() / tot, "Waitt, seen only poorly": (prior * poor * (1 - PD_POOR)).sum() / tot,
             "Waitt, geometry unknown": (prior * none * (1 - PD_UNKNOWN)).sum() / tot,
             "chart grey without Waitt data": (prior * np.clip(grey - data, 0, 1) * (1 - PD_CHART)).sum() / tot}
    areas = {"Waitt, held at a good range": good.sum() * cell, "Waitt, seen only poorly": poor.sum() * cell, "Waitt, geometry unknown": none.sum() * cell,
             "chart grey without Waitt data": np.clip(grey - data, 0, 1).sum() * cell}
    order = np.sort(post.ravel())[::-1]
    half_n = np.searchsorted(np.cumsum(order), 0.5) + 1
    dens_half = 0.5 / (half_n * cell) * 1e4               # per cent per 100 sq nm
    res["inside_the_surveys_after_them"] = {k: dict(share_of_remaining_chance=round(float(v), 4), sq_nm=round(float(areas[k])),
                                                    pct_per_100_sq_nm=round(float(v / areas[k] * 1e4), 3)) for k, v in kinds.items()}
    res["pct_per_100_sq_nm_in_the_best_half"] = round(float(dens_half), 3)
    for k, v in res["inside_the_surveys_after_them"].items():
        print("  %-32s %5.2f%% of what remains, in %5d sq nm: %.2f%% per 100 sq nm" % (k, 100 * v["share_of_remaining_chance"], v["sq_nm"], v["pct_per_100_sq_nm"]))
    print("  the best half of the map holds %.2f%% per 100 sq nm" % dens_half)

    # blocks: pooled share and its spread across the runs
    pooled = where.blocks(post)
    per = []
    for p in priors:
        q = p * (1 - f)
        per.append(where.blocks(q / q.sum()))
    keys = sorted(pooled, key=pooled.get, reverse=True)
    ranks = [sorted(b, key=b.get, reverse=True) for b in per]
    top5 = {k: sum(k in r[:5] for r in ranks) for k in keys[:60]}
    top20 = {k: sum(k in r[:20] for r in ranks) for k in keys[:60]}
    first = {k: sum(r[0] == k for r in ranks) for k in keys[:60]}
    rows, cum = [], 0.0
    for k in keys[:40]:
        al, ac = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
        e, n = al * where.U337[0] + ac * where.U067[0], al * where.U337[1] + ac * where.U067[1]
        cum += pooled[k]
        v = np.array([b.get(k, 0.0) for b in per])
        rows.append(dict(rank=len(rows) + 1, along_nm=al, across_nm=ac, lat=round(where.HOWLAND[0] + n / 60, 3),
                         lon=round(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0]))), 3), share_pct=round(100 * pooled[k], 3),
                         sd_across_runs_pct=round(100 * float(v.std()), 3), cumulative_pct=round(100 * cum, 2), runs_first=first[k], runs_in_top5=top5[k],
                         runs_in_top20=top20[k]))
    with open(os.path.join(O, "where_pooled.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    res["top_blocks"] = rows[:12]
    res["blocks_with_one_run_first"] = int(sum(v > 0 for v in first.values()))
    res["share_top16_pct"], res["share_top40_pct"] = round(100 * sum(pooled[k] for k in keys[:16]), 2), round(100 * sum(pooled[k] for k in keys[:40]), 2)
    post58, s58 = where.summarise(prior, grey, 0.9)
    reg, _ = where.regions(post, (grey > 0.5).astype(float))
    res["regions_after_sonar"] = reg
    for r in rows[:10]:
        print("  #%2d along %+5.0f across %+4.0f  %.3fN %.3fW  %.2f%% (sd %.2f)  first in %2d runs, top five in %2d, top twenty in %2d" % (
            r["rank"], r["along_nm"], r["across_nm"], r["lat"], -r["lon"], r["share_pct"], r["sd_across_runs_pct"], r["runs_first"], r["runs_in_top5"], r["runs_in_top20"]))
    # the three 20 nm squares of Slate's separate timed-flight model (R324), in the same line frame, and what a
    # survey of the best blocks would cost at 45 sq nm a day (a 1.3 km swath at 3.5 knots, turns and overlap taken off)
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    al, ac = where.to_line(*np.meshgrid(xc, yc))
    per_run = priors * (1 - f)
    per_run /= per_run.sum((1, 2), keepdims=True)
    res["squares_of_another_model"] = {}
    for name, (a0, c0) in (("G, north-west, centre 88 up the line and 12 west", (88, -12)), ("E, east, centre 14 up and 22 east", (14, 22)),
                           ("S, south-west of Baker, centre 48 down and 20 west", (-48, -20))):
        m = (np.abs(al - a0) <= 10) & (np.abs(ac - c0) <= 10)
        v = per_run[:, m].sum(1)
        res["squares_of_another_model"][name] = dict(share_pct=round(100 * float(post[m].sum()), 2), sd_across_runs_pct=round(100 * float(v.std()), 2))
        print("  20 nm square %-52s %.2f%% (sd %.2f)" % (name, 100 * post[m].sum(), 100 * v.std()))
    g, e_, s_ = (per_run[:, (np.abs(al - a0) <= 10) & (np.abs(ac - c0) <= 10)].sum(1) for a0, c0 in ((88, -12), (14, 22), (-48, -20)))
    res["squares_of_another_model"]["runs_led_by_G_E_S"] = [int(((g > e_) & (g > s_)).sum()), int(((e_ > g) & (e_ > s_)).sum()), int(((s_ > g) & (s_ > e_)).sum())]
    DAY = 45.0
    res["survey_days"] = {"sq_nm_a_day": DAY}
    for nb in (4, 16, 40):
        share = sum(pooled[k] for k in keys[:nb])
        res["survey_days"]["best %d blocks" % nb] = dict(sq_nm=nb * 100, days=round(nb * 100 / DAY), share_pct=round(100 * share, 1),
                                                          chance_found_pct=round(100 * share * PD_GOOD, 1))
        print("  best %2d blocks: %5d sq nm, %3d days, hold %.1f%%, chance of finding it %.1f%%" % (nb, nb * 100, nb * 100 / DAY, 100 * share, 100 * share * PD_GOOD))
    # what if rough ground hid it?  waitt_hide.py finds the scan of the public images gets back under a quarter of
    # planted aircraft shapes on about a third of the Waitt survey, mostly its eastern side.  The analysts of 2009
    # had the raw records and trained eyes, so this is a what-if, not a measurement of their search.
    hp = os.path.join(O, "waitt_hide.npz")
    if os.path.exists(hp):
        from pyproj import Transformer
        hz = np.load(hp)
        bad = hz["recovery"] < 0.25
        lon, lat = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True).transform(hz["east_m"][bad], hz["north_m"][bad])
        lon = np.where(lon > 0, lon - 360.0, lon)
        hh, _, _ = np.histogram2d((lat - where.HOWLAND[0]) * where.NM_PER_DEG,
                                  (lon - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0])), bins=[where.Y_EDGES, where.X_EDGES])
        rough = np.minimum(np.clip(hh * (128.0 / 1852.0) ** 2 / cell, 0, 1), good)
        res["rough_ground"] = dict(sq_nm=round(float(rough.sum() * cell)), share_of_the_map_before_the_searches=round(float((prior * rough).sum()), 4), what_if={})
        print("  rough ground inside the Waitt survey: %d sq nm, holding %.1f%% of the map before the searches" % (rough.sum() * cell, 100 * (prior * rough).sum()))
        for pdr in (0.9, 0.6, 0.3):
            fr = f - rough * (PD_GOOD - pdr)
            pr = prior * (1 - fr)
            tot_r = pr.sum()
            on = float((prior * rough * (1 - pdr)).sum() / tot_r)
            o2 = np.sort((pr / tot_r).ravel())[::-1]
            bl = where.blocks(pr / tot_r)
            kb = sorted(bl, key=bl.get, reverse=True)
            inside = [k for k in kb[:10] if float(np.mean(rough[(np.floor(al / 10) == k[0]) & (np.floor(ac / 10) == k[1])])) > 0.3]
            res["rough_ground"]["what_if"]["found %.1f of the time on rough ground" % pdr] = dict(
                chance_sonar_would_have_found_it=round(float((prior * fr).sum()), 3), sq_nm_holding_half=int((np.searchsorted(np.cumsum(o2), 0.5) + 1) * cell),
                share_of_what_remains_on_rough_ground=round(on, 4), pct_per_100_sq_nm=round(on / float(rough.sum() * cell) * 1e4, 2),
                top10_blocks_on_rough_ground=[dict(along_nm=int(k[0]) * 10 + 5, across_nm=int(k[1]) * 10 + 5, share_pct=round(100 * float(bl[k]), 2), rank=kb.index(k) + 1) for k in inside])
            print("    found %.1f there: sonar chance %.3f, rough ground keeps %.1f%% of what remains (%.2f%% per 100 sq nm), top-ten blocks on it: %s" % (
                pdr, (prior * fr).sum(), 100 * on, on / (rough.sum() * cell) * 1e4, [(k[0] * 10 + 5, k[1] * 10 + 5, kb.index(k) + 1) for k in inside]))
    np.savez_compressed(os.path.join(O, "where_pooled.npz"), prior=prior.astype(np.float32), after=post.astype(np.float32),
                        x_edges_nm=where.X_EDGES, y_edges_nm=where.Y_EDGES, found_share=f.astype(np.float32))
    json.dump(res, open(os.path.join(O, "where_pooled.json"), "w"), indent=1)
    where.figure(prior, post, grey, [dict(along_nm=r["along_nm"], across_nm=r["across_nm"]) for r in rows[:16]], name="where_pooled.png",
                 titles=("before the sonar searches (mean of %d runs)" % K, "after them, with the Waitt coverage as measured"), boxes=True)


if __name__ == "__main__":
    main()
