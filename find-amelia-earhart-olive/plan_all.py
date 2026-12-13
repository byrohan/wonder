#!/usr/bin/env python3
"""The search order of section 79 again, with everything varied and not only the radio.

Each assumption that any section of this folder has varied is changed one at a time on the consolidated map
(section 58, on the chart as placed in section 75): the reading of the radio, the navigation case, the error and
offset across the line, visibility and glare, the pattern flown on the line, the wind, the fuel, the silence,
the sonar's success, the chart's placing, and the two surveys with no public outline (1999 and 2023) laid where
they would take most.  For each the map is cut into 10 nm blocks.  No set of blocks holds up in the worst case
over all of them (three kinds of variant move the aircraft somewhere else altogether), so the order here is by
consensus: how many variants have a block in their own best 4,000 sq nm, then its median share.

    python3 plan_all.py        # out/plan_all.json, out/plan_all.csv, out/plan_all.png, out/plan_all_maps.npz  (about ten minutes)
"""
import csv
import json
import os

import numpy as np

import plan
import where
from where_pooled import unnoticed

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
RUNS = 4
SIZES = (10, 20, 40)
SIL = where.SIL
MODEL = {   # changes to the simulation, one at a time
    "navigation: no fix after Nukumanu": dict(scen_weights=(1, 0, 0, 0)),
    "navigation: one star fix": dict(scen_weights=(0, 1, 0, 0)),
    "navigation: wind measured at the fix": dict(scen_weights=(0, 0, 1, 0)),
    "navigation: late fix": dict(scen_weights=(0, 0, 0, 1)),
    "spread across the line 10 nm": dict(across_sd=10.0),
    "spread across the line 25 nm": dict(across_sd=25.0),
    "line fell 20 nm short of Howland": dict(across_mean=-20.0),
    "line overshot Howland by 20 nm": dict(across_mean=20.0),
    "no sun glare": dict(glare=None),
    "poor visibility": dict(see=(0.9, 3.0, 8.0), see_baker=(0.6, 2.0, 6.0), glare=(12.0, 5.0)),
    "good visibility": dict(see=(0.9, 8.0, 20.0), see_baker=(0.6, 5.0, 14.0), glare=(28.0, 12.0)),
    "one way north, no turning back": dict(reversals=False, first_north=1.0),
    "one way south, no turning back": dict(reversals=False, first_north=0.0),
    "first leg north (80%)": dict(first_north=0.8),
    "first leg south (80%)": dict(first_north=0.2),
    "short legs (8-20 min)": dict(leg_mean=(0.13, 0.33)),
    "long legs (45-90 min)": dict(leg_mean=(0.75, 1.5)),
    "drift east 4 kt": dict(drift_mean=4.0),
    "drift west-south-west 14 kt": dict(drift_mean=-14.0),
    "fuel ends soon after 2013": dict(soon_share=1.0),
    "half as likely to call": dict(silence=(0.4, 0.2, 0.9, 2000.0)),
    "silence heard only to 150 nm": dict(silence=SIL),
    "no silence test": dict(silence=None),
    "no relative radio-strength test": dict(strength_margin_db=None),
    "radio 6 dB stronger than at 1815": dict(strength_margin_db=6.0),
}


def model_maps():
    cache = os.path.join(O, "plan_all_maps.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        return {k: z["m%d" % i].astype(float) for i, k in enumerate(MODEL)}
    arr = where.arrivals()
    E = where.field()
    out = {}
    for name, ch in MODEL.items():
        P = dict(where.BASE, **where.CONS["consolidated"])
        P.update(ch)
        rng = np.random.default_rng(1937)
        g = 0.0
        for k in range(RUNS):
            a = {s: rng.choice(v, len(v)) + rng.normal(0, 1.0, len(v)) for s, v in arr.items()}
            g = g + where.run(P, a, E, seed=7000 + k)[0]
        out[name] = g / g.sum()                                  # before watchers and sonar
        print("map", name, flush=True)
    np.savez_compressed(cache, **{"m%d" % i: out[k].astype("float32") for i, k in enumerate(MODEL)})
    return out


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fs = np.load(os.path.join(O, "where_final_outline.npz"))["found_share"].astype(float)
    fs_isl = np.load(os.path.join(O, "where_final.npz"))["found_share"].astype(float)
    un = unnoticed()
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    norm = lambda m: m / m.sum()
    V = {}
    for name, m in zip(plan.NAMES, plan.maps()):                 # the ten radio readings, already less watchers and sonar
        V["radio: " + name] = m
    for name, g in model_maps().items():
        V[name] = norm(g * un * (1 - fs))
    base_prior = norm(V["radio: inside 87 nm"] / np.clip(un * (1 - fs), 1e-9, None))      # the consolidated map before watchers and sonar
    V["no watchers at Howland"] = norm(base_prior * (1 - fs))
    V["sonar found 70% of what the map credits"] = norm(base_prior * un * (1 - 0.7 * fs))
    V["sonar looked twice as well"] = norm(base_prior * un * (1 - fs) ** 2)
    V["chart placed by the islands (before section 75)"] = norm(base_prior * un * (1 - fs_isl))
    w99 = json.load(open(os.path.join(O, "where_1999.json")))["areas"]["2,000 square statute miles"]["the_worst_rectangle"]
    x0, y0 = w99["from_nm"]
    r99 = (XX >= x0) & (XX < x0 + w99["width_nm"]) & (YY >= y0) & (YY < y0 + w99["length_nm"])
    V["1999 survey lay across the north-west rim"] = norm(base_prior * un * (1 - fs) * (1 - 0.9 * r99))
    ves = [((lat - where.HOWLAND[0]) * 60, (lon - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0]))) for lat, lon in ((0.6050, -176.2082), (0.5352, -176.1867))]
    disc = np.zeros_like(fs, bool)
    for n_, e_ in ves:
        disc |= np.hypot(XX - e_, YY - n_) <= 9.0
    V["2023 survey covered 9 nm round its November vessel"] = norm(base_prior * un * (1 - fs) * (1 - 0.9 * disc))
    r23 = (XX >= -82) & (XX < -26) & (YY >= 28) & (YY < 98)                                  # section 74: the rectangle that takes most
    V["2023 survey lay where it takes most (section 74)"] = norm(base_prior * un * (1 - fs) * (1 - 0.9 * r23))
    names = list(V)
    bl = [where.blocks(V[k]) for k in names]
    keys = sorted(set().union(*bl))
    B = np.array([[b.get(k, 0.0) for k in keys] for b in bl])
    res = dict(variants=len(names), runs_per_new_map=RUNS, by_size={})
    # the consensus order: blocks ranked by how many variants have them in their own best 4,000 sq nm, then by median share
    n40 = [set(np.argsort(B[r])[::-1][:40].tolist()) for r in range(len(B))]
    votes = np.array([sum(i in o for o in n40) for i in range(len(keys))])
    med = np.median(B, 0)
    order = [int(i) for i in np.lexsort((-med, -votes))[:60]]
    i87 = names.index("radio: inside 87 nm")
    made87 = np.argsort(B[i87])[::-1]
    pj = json.load(open(os.path.join(O, "plan.json")))["order"]

    def key_of(lat, lon):
        n_ = (lat - where.HOWLAND[0]) * 60
        e_ = (lon - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0]))
        al, ac = where.to_line(e_, n_)
        return (int(np.floor(al / 10)), int(np.floor(ac / 10)))
    radio_order = [keys.index(key_of(r["lat"], r["lon"])) for r in pj]
    for n in SIZES:
        opt = np.sort(B, 1)[:, ::-1][:, :n].sum(1)
        ratio = B[:, order[:n]].sum(1) / opt
        held = B[:, order[:n]].sum(1)
        rr = B[:, radio_order[:n]].sum(1) / opt
        r87 = B[:, made87[:n]].sum(1) / opt
        worst, pick, w, _ = plan.robust(B, n, rounds=800)
        j = np.argsort(ratio)
        res["by_size"]["%d blocks (%d sq nm)" % (n, 100 * n)] = dict(
            consensus_order=dict(
                share_of_what_remains_held=dict(least=round(float(held.min()), 3), lower_quartile=round(float(np.quantile(held, 0.25)), 3), median=round(float(np.median(held)), 3), most=round(float(held.max()), 3)),
                share_of_the_best_possible=dict(least=round(float(ratio.min()), 3), lower_quartile=round(float(np.quantile(ratio, 0.25)), 3), median=round(float(np.median(ratio)), 3)),
                variants_where_it_keeps_three_quarters_or_more=int((ratio >= 0.75).sum()), variants_where_it_keeps_under_half=int((ratio < 0.5).sum()),
                the_variants_under_half={names[i]: round(float(ratio[i]), 3) for i in j if ratio[i] < 0.5},
                all_variants={names[i]: [round(float(held[i]), 3), round(float(ratio[i]), 3)] for i in range(len(names))}),
            the_order_of_section_79=dict(median=round(float(np.median(rr)), 3), variants_under_half=int((rr < 0.5).sum())),
            the_present_map_alone=dict(median=round(float(np.median(r87)), 3), variants_under_half=int((r87 < 0.5).sum())),
            a_strict_worst_case_set_keeps_at_least=round(float(worst), 3))
    rows = []
    for j, i in enumerate(order, 1):
        k = keys[i]
        a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
        e, n_ = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
        rows.append(dict(rank=j, lat=round(float(where.HOWLAND[0] + n_ / 60), 3), lon=round(float(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0])))), 3),
                         nm_from_howland=round(float(np.hypot(e, n_)), 1), bearing=int(round(np.degrees(np.arctan2(e, n_)) % 360)),
                         in_the_best_4000_sq_nm_of_how_many_variants=int(votes[i]),
                         share_pct_lower_quartile=round(100 * float(np.quantile(B[:, i], 0.25)), 2), share_pct_median=round(100 * float(med[i]), 2), share_pct_most=round(100 * float(B[:, i].max()), 2),
                         in_section_79_first_20=bool(i in radio_order[:20])))
    res["order"] = rows
    res["variant_names"] = names
    json.dump(res, open(os.path.join(O, "plan_all.json"), "w"), indent=1)
    with open(os.path.join(O, "plan_all.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    for k_, v_ in res["by_size"].items():
        c_ = dict(v_["consensus_order"])
        c_.pop("all_variants")
        print(k_, json.dumps(c_), v_["the_order_of_section_79"], v_["the_present_map_alone"], v_["a_strict_worst_case_set_keeps_at_least"])
    for r in rows[:40]:
        print(list(r.values()))
    order = order[:40]
    fig, ax = plt.subplots(figsize=(8, 10.5))
    ax.imshow(np.mean(list(V.values()), 0), origin="lower", extent=[where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]], cmap="inferno")
    ax.contour(xc, yc, fs, levels=[0.3], colors="cyan", linewidths=0.6)
    for j, i in enumerate(order, 1):
        k = keys[i]
        cor = [(k[0] + da) * 10 * where.U337 + (k[1] + dc) * 10 * where.U067 for da, dc in ((0, 0), (1, 0), (1, 1), (0, 1), (0, 0))]
        ax.plot(*np.array(cor).T, color="w" if j <= 20 else "0.6", lw=1.0 if j <= 20 else 0.6)
        ax.text(*np.mean(cor[:4], 0), str(j), color="w", fontsize=6, ha="center", va="center")
    ax.plot(0, 0, "c+", ms=10)
    ax.plot(*where.BAKER_XY, "cx", ms=8)
    ax.set_xlim(-90, 80)
    ax.set_ylim(-90, 130)
    ax.set_xlabel("nm east of Howland")
    ax.set_ylabel("nm north of Howland")
    ax.set_title("the consensus order over %d variants of the map (first 20 in white)\nbackground: their mean; cyan: searched ground" % len(names), fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "plan_all.png"), dpi=80)


if __name__ == "__main__":
    main()
