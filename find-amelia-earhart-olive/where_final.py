#!/usr/bin/env python3
"""The map of section 60 with the sonar's chance on each kind of seabed taken from the raw records.

Section 60 gave every piece of Waitt seabed held at a good range the same chance of detection, 0.9.  Two
later results say that is wrong in both directions:

  on sediment   the 2009 team went back for returns as weak as 3 times the floor and identified objects
                the size of an oil drum (section 66).  A whole aircraft there was not missed: 0.95.
  on rock       aircraft planted in the raw records are found far less often as the ground roughens
                (section 68, waitt_plant.py).  The share found there, as a fraction of the share found on
                sediment at the same rate of false alarms, scales the 0.95.

The roughness of every 128 m of the survey is in out/waitt_hide.npz.  Everything else is as in section 60:
strips seen only under the vehicle 0.4, ground with no listed track 0.8, the Nauticos part of the chart 0.9
(no public data to measure), 64 pooled runs for the map before the searches.

Writes out/where_final.json, out/where_final.csv (the 40 best ten-mile blocks) and out/where_final.png.
Needs out/where_pooled.npz, out/waitt_lines.npz, out/waitt_hide.npz, out/waitt_plant.json.
"""
import csv
import json
import os

import numpy as np

import where
from where_pooled import PD_CHART, PD_POOR, PD_UNKNOWN

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
PD_SEDIMENT = 0.95
CENTRAL = ("whole", 20.0, 1.0)          # shape, echo as a multiple of the sediment floor, false alarms per sq km
VARIANTS = [("whole", 20.0, 3.0), ("whole", 20.0, 0.3), ("whole", 10.0, 1.0), ("whole", 50.0, 1.0), ("centre section", 20.0, 1.0), ("centre section", 10.0, 1.0)]


def curve(plant, shape, K, rate):
    """Share found by roughness, relative to smooth ground: roughness values and the ratio at each."""
    key = "%s, %g times the sediment floor, bright and shadow" % (shape, K)
    col = "found at %g false alarms per sq km" % rate
    kinds = [k for k, v in plant.items() if isinstance(v, dict) and "mean_roughness" in v]
    kinds.sort(key=lambda k: plant[k]["mean_roughness"])
    r = np.array([plant[k]["mean_roughness"] for k in kinds])
    f = np.array([plant[k][key][col] for k in kinds])
    return r, np.clip(f / max(f[0], 1e-6), 0, 1), f


def layer(z, grey, tiles, r, rel):
    """Chance per cell that the surveys would have found an aircraft lying in it."""
    data, good, none = z["data"], z["good"], z["none"]
    poor = np.clip(data - good - none, 0, 1)
    rest = np.clip(grey - data, 0, 1)
    pd_tile = PD_SEDIMENT * np.interp(tiles["roughness"], r, rel)
    s, _, _ = np.histogram2d(tiles["y"], tiles["x"], bins=[where.Y_EDGES, where.X_EDGES], weights=pd_tile)
    n, _, _ = np.histogram2d(tiles["y"], tiles["x"], bins=[where.Y_EDGES, where.X_EDGES])
    pd_good = np.where(n > 0, s / np.maximum(n, 1), PD_SEDIMENT)
    return np.clip(good * pd_good + poor * PD_POOR + none * PD_UNKNOWN + rest * PD_CHART, 0, 1), pd_good


def main(reg=None, tag=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pyproj import Transformer
    zp = np.load(os.path.join(O, "where_pooled.npz"))
    prior = zp["prior"].astype(float)
    prior /= prior.sum()
    old = zp["found_share"].astype(float)
    z = np.load(os.path.join(O, "waitt_lines.npz"))
    P = dict(where.BASE, **where.CONS["consolidated"])
    grey, _ = where.chart_mask(reg or P["registration"], P["erode"])
    hz = np.load(os.path.join(O, "waitt_hide.npz"))
    lon, lat = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True).transform(hz["east_m"], hz["north_m"])
    lon = np.where(lon > 0, lon - 360.0, lon)
    tiles = dict(roughness=hz["roughness"], y=(lat - where.HOWLAND[0]) * where.NM_PER_DEG,
                 x=(lon - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0])))
    plant = json.load(open(os.path.join(O, "waitt_plant.json")))
    cell = where.CELL ** 2
    xc = (where.X_EDGES[:-1] + where.X_EDGES[1:]) / 2
    yc = (where.Y_EDGES[:-1] + where.Y_EDGES[1:]) / 2
    al, ac = where.to_line(*np.meshgrid(xc, yc))
    res = dict(detection=dict(sediment=PD_SEDIMENT, poor=PD_POOR, unknown=PD_UNKNOWN, chart=PD_CHART),
               section_60=dict(chance_sonar_would_have_found_it=round(float((prior * old).sum()), 3)), cases={})

    def case(shape, K, rate):
        r, rel, f = curve(plant, shape, K, rate)
        fs, pd_good = layer(z, grey, tiles, r, rel)
        post = prior * (1 - fs)
        tot = post.sum()
        post /= tot
        o = np.sort(post.ravel())[::-1]
        bl = where.blocks(post)
        keys = sorted(bl, key=bl.get, reverse=True)
        inside = z["good"] * (prior * (1 - pd_good)) / tot                # what remains on Waitt seabed held at a good range
        return dict(r=r, rel=rel, f=f, fs=fs, post=post, bl=bl, keys=keys, pd_good=pd_good,
                    found=float((prior * fs).sum()), half=int((np.searchsorted(np.cumsum(o), 0.5) + 1) * cell),
                    inside=float(inside.sum()), mean_pd=float((z["good"] * pd_good).sum() / z["good"].sum()))

    def rows_of(c, n=40):
        rows, cum = [], 0.0
        for k in c["keys"][:n]:
            a0, c0 = (k[0] + 0.5) * 10, (k[1] + 0.5) * 10
            e, nn = a0 * where.U337[0] + c0 * where.U067[0], a0 * where.U337[1] + c0 * where.U067[1]
            m = (np.floor(al / 10) == k[0]) & (np.floor(ac / 10) == k[1])
            cum += c["bl"][k]
            rows.append(dict(rank=len(rows) + 1, along_nm=a0, across_nm=c0, lat=round(where.HOWLAND[0] + nn / 60, 3),
                             lon=round(where.HOWLAND[1] + e / (60 * np.cos(np.radians(where.HOWLAND[0]))), 3), share_pct=round(100 * c["bl"][k], 2),
                             cumulative_pct=round(100 * cum, 2), share_of_block_surveyed_by_waitt=round(float(z["good"][m].mean()), 2),
                             mean_detection_there=round(float((z["good"] * c["pd_good"])[m].sum() / max(z["good"][m].sum(), 1e-9)), 2) if z["good"][m].sum() > 0 else None))
        return rows

    # the ten-mile block on the rock between Howland and Baker, west of the line (section 62)
    n0, e0 = (0.479 - where.HOWLAND[0]) * 60, (-176.749 - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0]))
    a0, c0 = where.to_line(e0, n0)
    ROCK = (int(np.floor(a0 / 10)), int(np.floor(c0 / 10)))
    rockm = (np.floor(al / 10) == ROCK[0]) & (np.floor(ac / 10) == ROCK[1])
    # all Waitt seabed with tiles rougher than 18, as a share of each cell
    s18, _, _ = np.histogram2d(tiles["y"], tiles["x"], bins=[where.Y_EDGES, where.X_EDGES], weights=(tiles["roughness"] >= 18).astype(float))
    rough18 = np.minimum(np.clip(s18 * (128.0 / 1852.0) ** 2 / cell, 0, 1), z["good"])

    def rock(c):
        tot = (prior * (1 - c["fs"])).sum()
        return dict(rank_of_the_rock_block_between_Howland_and_Baker=c["keys"].index(ROCK) + 1, its_share_pct=round(100 * c["bl"][ROCK], 2),
                    detection_in_it=round(float((z["good"] * c["pd_good"])[rockm].sum() / max(z["good"][rockm].sum(), 1e-9)), 2),
                    share_of_what_remains_on_ground_rougher_than_18_pct=round(100 * float((prior * rough18 * (1 - c["pd_good"])).sum() / tot), 1))

    cen = case(*CENTRAL)
    rows = rows_of(cen)
    with open(os.path.join(O, "where_final" + tag + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    res["share_found_by_roughness"] = dict(roughness=[round(float(v), 1) for v in cen["r"]], found=[round(float(v), 3) for v in cen["f"]],
                                           relative_to_sediment=[round(float(v), 3) for v in cen["rel"]])
    res["central"] = dict(case="%s aircraft, %g times the sediment floor, %g false alarms per sq km" % CENTRAL,
                          chance_sonar_would_have_found_it=round(cen["found"], 3), sq_nm_holding_half=cen["half"],
                          mean_detection_on_waitt_seabed_held_at_a_good_range=round(cen["mean_pd"], 3),
                          share_of_what_remains_inside_that_seabed=round(cen["inside"], 3), top_blocks=rows[:12],
                          share_top4_pct=round(100 * sum(cen["bl"][k] for k in cen["keys"][:4]), 1),
                          share_top16_pct=round(100 * sum(cen["bl"][k] for k in cen["keys"][:16]), 1), **rock(cen))
    res["ground_rougher_than_18_sq_nm"] = round(float(rough18.sum() * cell))
    print(json.dumps({k: v for k, v in res["central"].items() if k != "top_blocks"}))
    for r in rows[:12]:
        print("  #%2d %.3fN %.3fW  %.2f%%  Waitt share %.2f  detection there %s" % (r["rank"], r["lat"], -r["lon"], r["share_pct"], r["share_of_block_surveyed_by_waitt"], r["mean_detection_there"]))
    top = set(cen["keys"][:10])
    for v in VARIANTS:
        c = case(*v)
        res["cases"]["%s aircraft, %g times the sediment floor, %g false alarms per sq km" % v] = dict(
            chance_sonar_would_have_found_it=round(c["found"], 3), sq_nm_holding_half=c["half"], mean_detection_on_good_waitt_seabed=round(c["mean_pd"], 3),
            share_of_what_remains_inside_that_seabed=round(c["inside"], 3), relative_to_sediment=[round(float(x), 3) for x in c["rel"]],
            first_block=dict(lat=rows_of(c, 1)[0]["lat"], lon=rows_of(c, 1)[0]["lon"], share_pct=rows_of(c, 1)[0]["share_pct"]),
            of_the_central_top_ten_still_in_the_top_ten=len(top & set(c["keys"][:10])), **rock(c))
        print(v, json.dumps(res["cases"]["%s aircraft, %g times the sediment floor, %g false alarms per sq km" % v]))
    json.dump(res, open(os.path.join(O, "where_final" + tag + ".json"), "w"), indent=1)
    np.savez_compressed(os.path.join(O, "where_final" + tag + ".npz"), prior=prior.astype(np.float32), after=cen["post"].astype(np.float32),
                        x_edges_nm=where.X_EDGES, y_edges_nm=where.Y_EDGES, found_share=cen["fs"].astype(np.float32))

    fig, ax = plt.subplots(1, 3, figsize=(20, 7.5))
    ext = [where.X_EDGES[0], where.X_EDGES[-1], where.Y_EDGES[0], where.Y_EDGES[-1]]
    ax[0].imshow(np.where(cen["fs"] > 0.01, cen["fs"], np.nan), origin="lower", extent=ext, cmap="viridis", vmin=0, vmax=1)
    ax[0].set_title("chance the surveys would have found an aircraft lying there\n(yellow: nearly certain; dark: rock, edges and gaps)", fontsize=10)
    oldpost = prior * (1 - old)
    oldpost /= oldpost.sum()
    vm = float(np.percentile(cen["post"][cen["post"] > 0], 99.7))
    ax[1].imshow(oldpost, origin="lower", extent=ext, cmap="magma_r", vmin=0, vmax=vm)
    ax[1].set_title("what remains, every good pass at 0.9 (section 60)", fontsize=10)
    ax[2].imshow(cen["post"], origin="lower", extent=ext, cmap="magma_r", vmin=0, vmax=vm)
    ax[2].set_title("what remains, detection by kind of seabed\nnumbers: the ten leading ten-mile blocks", fontsize=10)
    for r in rows[:10]:
        e = (r["lon"] - where.HOWLAND[1]) * 60 * np.cos(np.radians(where.HOWLAND[0]))
        n = (r["lat"] - where.HOWLAND[0]) * 60
        ax[2].text(e, n, str(r["rank"]), color="tab:blue", fontsize=9, ha="center", va="center", fontweight="bold")
    for a in ax:
        a.plot(0, 0, "k^", ms=6)
        a.plot(*where.BAKER_XY, "k^", ms=5)
        a.set_xlim(-90, 70)
        a.set_ylim(-110, 140)
        a.set_xlabel("nm east of Howland")
        a.set_ylabel("nm north of Howland")
    fig.suptitle("Where a sea ending near Howland leaves the aircraft, with the 2009 sonar's chance measured by kind of seabed. Sonar data: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "where_final" + tag + ".png"), dpi=100)


if __name__ == "__main__":
    import sys
    # "outline": the chart placed by chart_fit.py (section 75) instead of by its island marks; writes where_final_outline.*
    main(*((sys.argv[1], "_" + sys.argv[1]) if len(sys.argv) > 1 else ()))
