#!/usr/bin/env python3
"""Where could the 2023 survey with no public footprint have been, given what the satellite did and did not see?

Section 67 asked how much of the map a survey of 5,200 square statute miles could have taken if all that
is known is that it held its sonar target, 100 statute miles west of Howland.  Section 73 adds a fact: in
the 2023 season the Sentinel-2 passes show no vessel anywhere in their band west of Howland, and one vessel
for five days 28 nm east-south-east of it.  A ship that spent its weeks inside the band would have been
seen; ships_expected.npz says how often, cell by cell.

For every rectangle of section 67 (3,930 sq nm, 40 to 120 nm wide, holding the point 87 nm from Howland on
a bearing of 250 to 290 degrees) this works out the number of sightings expected had the ship spent D days
spread evenly over it, and from that the chance of the none that were seen.  Rectangles are then weighted
by that chance.

    python3 where_seen.py      # out/where_seen.json, out/where_seen.csv, out/where_seen.png
    python3 where_seen.py outline     # the same on the map of section 75 (where_final_outline.npz)

Needs out/where_final.npz (where_final.py), out/ships_expected.npz and out/ships.json (ships.py).
"""
import csv
import json
import os

import numpy as np

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
AREA = 3930.0            # sq nm: 5,200 square statute miles
SEASON = 138.0           # days in the 2023 season of ships.py, 25 August to 10 January
PD = 0.9                 # chance the survey would have found an aircraft on ground it covered
CASES = {"central": dict(days=60, stage10=0.7), "short stay, weak second stage": dict(days=45, stage10=0.5), "long stay": dict(days=80, stage10=0.8)}
DISC = 9.0               # nm: radius round the November 2023 pair taken as searched in the last scenario (250 sq nm, five days' work)


def rects(xe, ye):
    out = []
    for w in range(40, 122, 4):
        h = AREA / w
        for x0 in np.arange(xe[0] + 2, xe[-1] - w - 2, 2.0):
            for y0 in np.arange(ye[0] + 2, ye[-1] - h - 2, 2.0):
                out.append((x0, x0 + w, y0, y0 + h))
    r = np.array(out)
    keep = np.zeros(len(r), bool)
    for brg in range(250, 292, 4):
        px, py = 87.0 * np.sin(np.radians(brg)), 87.0 * np.cos(np.radians(brg))
        keep |= (r[:, 0] <= px) & (px <= r[:, 1]) & (r[:, 2] <= py) & (py <= r[:, 3])
    return r[keep]


def wq(v, w, q):
    o = np.argsort(v)
    c = np.cumsum(w[o]) / w.sum()
    return float(v[o][np.searchsorted(c, q)])


def top(post, n=12):
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    bl = where.blocks(post)
    rows = []
    for k in sorted(bl, key=bl.get, reverse=True)[:n]:
        a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
        e, nn = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
        rows.append(dict(rank=len(rows) + 1, lat=round(where.HOWLAND[0] + nn / 60, 3), lon=round(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0]))), 3),
                         share_pct=round(100 * bl[k], 2), nm_east_of_howland=round(float(e), 1), nm_north_of_howland=round(float(nn), 1)))
    return rows


def main(tag=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    z = np.load(os.path.join(O, "where_final" + tag + ".npz"))
    after = z["after"].astype(float)
    after /= after.sum()
    xe, ye = z["x_edges_nm"], z["y_edges_nm"]
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    kx = 60.0 * np.cos(np.radians(where.HOWLAND[0]))
    lon, lat = where.HOWLAND[1] + XX / kx, where.HOWLAND[0] + YY / 60.0
    s = np.load(os.path.join(O, "ships_expected.npz"))
    i = np.searchsorted(s["lat_edges"], lat) - 1
    j = np.searchsorted(s["lon_edges"], lon) - 1
    ok = (i >= 0) & (i < s["search_2023"].shape[0]) & (j >= 0) & (j < s["search_2023"].shape[1])
    E = np.where(ok, s["search_2023"][np.clip(i, 0, s["search_2023"].shape[0] - 1), np.clip(j, 0, s["search_2023"].shape[1] - 1)], 0.0)
    E = np.nan_to_num(E)
    csA = np.pad(np.cumsum(np.cumsum(after, 0), 1), ((1, 0), (1, 0)))
    csE = np.pad(np.cumsum(np.cumsum(E, 0), 1), ((1, 0), (1, 0)))
    R = rects(xe, ye)
    i0, i1 = np.searchsorted(xe, R[:, 0]), np.searchsorted(xe, R[:, 1])
    j0, j1 = np.searchsorted(ye, R[:, 2]), np.searchsorted(ye, R[:, 3])
    box = lambda cs: cs[j1, i1] - cs[j0, i1] - cs[j1, i0] + cs[j0, i0]
    share = box(csA)
    meanE = box(csE) / ((i1 - i0) * (j1 - j0))
    in_band = box(np.pad(np.cumsum(np.cumsum((E > 0).astype(float), 0), 1), ((1, 0), (1, 0)))) / ((i1 - i0) * (j1 - j0))
    res = dict(rectangles=int(len(R)), area_sq_nm=AREA, share_of_the_map_inside=dict(
        unweighted=dict(median=round(float(np.median(share)), 4), ninety_fifth=round(float(np.quantile(share, 0.95)), 4), most=round(float(share.max()), 4))), cases={})
    layers = {}
    for name, c in CASES.items():
        lam = c["stage10"] * c["days"] / SEASON * meanE
        w = np.exp(-lam)
        cov = np.zeros((len(ye), len(xe)))
        np.add.at(cov, (j0, i0), w)
        np.add.at(cov, (j1, i1), w)
        np.add.at(cov, (j0, i1), -w)
        np.add.at(cov, (j1, i0), -w)
        cov = np.cumsum(np.cumsum(cov, 0), 1)[:-1, :-1] / w.sum()
        layers[name] = cov
        alive = w >= 0.05
        b = np.argmax(np.where(alive, share, -1))
        res["cases"][name] = dict(
            days_on_the_ground=c["days"], second_stage_keeps=c["stage10"],
            rectangles_ruled_out_at_95_pct=round(float((~alive).mean()), 3),
            share_inside_weighted=dict(mean=round(float((share * w).sum() / w.sum()), 4), median=round(wq(share, w, 0.5), 4), ninety_fifth=round(wq(share, w, 0.95), 4)),
            most_among_rectangles_not_ruled_out=round(float(share[b]), 4),
            that_rectangle=dict(west_edge_nm=float(R[b, 0]), east_edge_nm=float(R[b, 1]), south_edge_nm=float(R[b, 2]), north_edge_nm=round(float(R[b, 3]), 1),
                                share_of_it_inside_the_satellite_band=round(float(in_band[b]), 2), chance_of_no_sighting=round(float(w[b]), 3)),
            chance_of_no_sighting_for_the_worst_rectangle_of_section_67=round(float(w[np.argmax(share)]), 4),
            expected_removed_from_the_map=round(float(PD * (after * cov).sum()), 4))
    # how the weight splits by where the rectangle lies
    c0 = CASES["central"]
    w = np.exp(-c0["stage10"] * c0["days"] / SEASON * meanE)
    west = R[:, 1] <= -40
    north = (R[:, 2] >= 20) & ~west
    res["where_the_weight_lies_central"] = {
        "rectangles whose east edge is 40 nm or more west of Howland": dict(prior=round(float(west.mean()), 3), after=round(float(w[west].sum() / w.sum()), 3), mean_share_of_map=round(float((share * w)[west].sum() / w[west].sum()), 4)),
        "rectangles wholly north of 20 nm north of Howland (1.14N), reaching east of 40 nm west": dict(prior=round(float(north.mean()), 3), after=round(float(w[north].sum() / w.sum()), 3), mean_share_of_map=round(float((share * w)[north].sum() / max(w[north].sum(), 1e-12)), 4)),
        "the rest (reaching into the band nearer than 40 nm west)": dict(prior=round(float((~west & ~north).mean()), 3), after=round(float(w[~west & ~north].sum() / w.sum()), 3))}
    # the vessels of ships.py on the map
    V = json.load(open(os.path.join(O, "ships.json")))["vessels"]
    fs = z["found_share"].astype(float)
    res["vessels_on_the_map"] = []
    for v in V:
        x, y = (v["lon"] - where.HOWLAND[1]) * kx, (v["lat"] - where.HOWLAND[0]) * 60.0
        d = np.hypot(XX - x, YY - y)
        res["vessels_on_the_map"].append(dict(when=v["when"][:10], lat=v["lat"], lon=v["lon"], nm_east_of_howland=round(float(x), 1), nm_north_of_howland=round(float(y), 1),
                                              earlier_surveys_chance_of_finding_an_aircraft_there=round(float(fs[np.unravel_index(np.argmin(d), d.shape)]), 2),
                                              map_share_within_5_nm_pct=round(100 * float(after[d <= 5].sum()), 2), map_share_within_10_nm_pct=round(100 * float(after[d <= 10].sum()), 2)))
    # scenarios
    cov = layers["central"]
    nov = [v for v in V if v["when"].startswith("2023-11")]
    x, y = np.mean([(v["lon"] - where.HOWLAND[1]) * kx for v in nov]), np.mean([(v["lat"] - where.HOWLAND[0]) * 60.0 for v in nov])
    disc = (np.hypot(XX - x, YY - y) <= DISC).astype(float)
    sc = {"as published (section 69)": after,
          "less the 2023 survey as the satellite leaves it": after * (1 - PD * cov),
          "less that and %g nm round the November 2023 vessel" % DISC: after * (1 - PD * cov) * (1 - PD * disc)}
    res["scenarios"] = {}
    rows = []
    for name, m in sc.items():
        taken = 1 - m.sum()
        p = m / m.sum()
        t = top(p)
        res["scenarios"][name] = dict(taken_from_the_map=round(float(taken), 4), east_of_howland=round(float(p[XX > 0].sum()), 3),
                                      beyond_45_nm_west=round(float(p[XX < -45].sum()), 3), north_of_1_2N=round(float(p[lat > 1.2].sum()), 3), top_blocks=t[:8])
        rows += [dict(scenario=name, **r) for r in t]
    with open(os.path.join(O, "where_seen" + tag + ".csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    json.dump(res, open(os.path.join(O, "where_seen" + tag + ".json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "scenarios"}, indent=1))
    for k, v in res["scenarios"].items():
        print(k, {a: b for a, b in v.items() if a != "top_blocks"})
        for r in v["top_blocks"][:6]:
            print("   #%d %.3fN %.3fW %.2f%%" % (r["rank"], r["lat"], -r["lon"], r["share_pct"]))

    fig, ax = plt.subplots(1, 3, figsize=(19, 7))
    ext = [xe[0], xe[-1], ye[0], ye[-1]]
    ax[0].imshow(np.where(E > 0, E, np.nan), origin="lower", extent=ext, cmap="viridis")
    ax[0].set_title("sightings expected in the 2023 season of a vessel\nstaying at each place (blank: outside the satellite band)", fontsize=10)
    ax[1].imshow(cov, origin="lower", extent=ext, cmap="magma", vmin=0)
    ax[1].set_title("chance each place lay inside the 2023 survey,\nover rectangles weighted by the absence of sightings", fontsize=10)
    last = list(sc.values())[-1]
    ax[2].imshow(last / last.sum(), origin="lower", extent=ext, cmap="inferno")
    ax[2].set_title("the map less the weighted survey and the ground\nround the November 2023 vessel", fontsize=10)
    for a in ax:
        a.plot(0, 0, "w+", ms=10)
        for v in V:
            a.plot((v["lon"] - where.HOWLAND[1]) * kx, (v["lat"] - where.HOWLAND[0]) * 60.0, "o", mfc="none", mec="cyan", ms=7)
        a.set_xlim(-140, 80)
        a.set_ylim(-100, 140)
        a.set_xlabel("nm east of Howland")
    ax[0].set_ylabel("nm north of Howland")
    plt.tight_layout()
    plt.savefig(os.path.join(O, "where_seen" + tag + ".png"), dpi=80)


if __name__ == "__main__":
    import sys
    main("_" + sys.argv[1] if len(sys.argv) > 1 else "")      # "outline": on the map with the chart placed by chart_fit.py (section 75)
