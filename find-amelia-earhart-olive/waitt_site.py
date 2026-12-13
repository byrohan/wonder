"""A contact in its setting: every hard return within 1.2 km of a spot, from every raw pass that saw the ground.

waitt_contacts.py looks at 180 m around a candidate.  Whether a hard object is alone on mud or one of a
family of outcrops is the first thing a sonar analyst asks, and it needs the wider ground.  This script
fetches every raw file whose track runs within 1.3 km of the spot, lays each swath out on the map (75 to
550 m of ground range each side), and lists the compact hard returns in it: at least 5 times the floor over
4 m of range in two successive pings.  Returns from different passes within 45 m of each other are one
object (two dives' navigation differs by some tens of metres); an object is "confirmed" when at least two
passes show it.

    python3 waitt_site.py                     # the contact of section 64, 0.24114N 176.66780W
    python3 waitt_site.py LAT LON NAME        # any other spot (west longitude negative)

Writes out/waitt_site_NAME.json, .csv and .png.  About 0.5 GB of raw files, fetched and deleted in turn.
"""
import csv
import json
import os
import sys
import warnings

import numpy as np
from scipy import ndimage

import waitt_raw as wr
from waitt_clutter import GMAX, GMIN, STEP, strip

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
REACH = 1200.0
LEVEL = 5.0


def returns(rec, e, n):
    """Hard returns of one file within REACH of the spot, and the ground of that circle the file covered."""
    out, cover = [], []
    for c, r in rec.items():
        sp = float(np.median(np.hypot(np.diff(r["x"]), np.diff(r["y"]))))
        if sp < 0.5 or abs(np.median(r["alt"]) - 60) > 25:
            continue
        k = 15
        dx = np.gradient(np.convolve(r["x"], np.ones(k) / k, "same"))
        dy = np.gradient(np.convolve(r["y"], np.ones(k) / k, "same"))
        nm = np.maximum(np.hypot(dx, dy), 1e-6)
        ux, uy = dx / nm, dy / nm
        sgn = 1.0 if c == 1 else -1.0                         # starboard is to the right of the track
        img = strip(r)
        g = GMIN + (np.arange(img.shape[1]) + 0.5) * STEP
        rel = img / np.maximum(ndimage.uniform_filter1d(np.median(img, axis=0), 41), 1e-9)
        sm = ndimage.uniform_filter1d(rel, int(4.0 / STEP), axis=1)
        sm = np.minimum(sm[:-1], sm[1:])
        # the ground this channel covered inside the circle, on a 25 m grid
        pj, gj = np.meshgrid(np.arange(k, img.shape[0] - k, 6), np.arange(0, img.shape[1], 50), indexing="ij")
        cx = r["x"][pj] + sgn * g[gj] * uy[pj]
        cy = r["y"][pj] - sgn * g[gj] * ux[pj]
        ok = np.hypot(cx - e, cy - n) <= REACH
        cover.append(np.column_stack([np.round((cx[ok] - e) / 25.0), np.round((cy[ok] - n) / 25.0)]).astype(int))
        lab, _ = ndimage.label(sm >= LEVEL)
        for i, (ys, xs) in enumerate(ndimage.find_objects(lab)):
            along, across = (ys.stop - ys.start + 1) * sp, (xs.stop - xs.start) * STEP
            if ys.start < k or ys.stop > img.shape[0] - k:
                continue
            m = lab[ys, xs] == i + 1
            py, px = ndimage.center_of_mass(m)
            p, q = int(ys.start + py), int(xs.start + px)
            x = r["x"][p] + sgn * g[q] * uy[p]
            y = r["y"][p] - sgn * g[q] * ux[p]
            if np.hypot(x - e, y - n) > REACH:
                continue
            far = rel[ys, xs.stop + 4:xs.stop + 24]
            beam = wr.BEAM * float(np.hypot(g[q], r["alt"][p]))
            out.append(dict(x=float(x), y=float(y), peak=float(sm[ys, xs].max()), along=float(along), length=float(max(along - beam, 0.0)), across=float(across),
                            shadow=bool(far.size and np.median(far) < 0.5), range_m=float(g[q]), side="starboard" if c else "port"))
    return out, (np.unique(np.vstack(cover), axis=0) if cover else np.zeros((0, 2), int))


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lat, lon, name = (float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]) if len(sys.argv) > 3 else (0.24114, -176.66780, "A")
    e, n = wr.TO_UTM.transform(lon, lat)
    segs = [s for s in wr.near(e, n, reach=REACH + 100.0)]
    wr.J = wr.J + "_site"
    cache = os.path.join(wr.D, "site_%s.npz" % name)
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        allr, covers, files = list(z["allr"]), list(z["covers"]), list(z["files"])
    else:
        allr, covers, files = [], [], []
        # files that follow one another on a dive are read as one record, so that nothing is lost at the joins
        segs.sort(key=lambda s: (s["cruise"], s["dive"], s["name"]))
        runs = []
        for s in segs:
            num = int(s["name"][4:11])
            if runs and runs[-1][-1]["dive"] == s["dive"] and runs[-1][-1]["cruise"] == s["cruise"] and int(runs[-1][-1]["name"][4:11]) == num - 1:
                runs[-1].append(s)
            else:
                runs.append([s])
        for run in runs:
            recs = []
            for s in run:
                if not wr.fetch([s]):
                    continue
                try:
                    recs.append(wr.read_jsf(wr.path_of(s)))
                    files.append("%s %s %s" % (s["dive"], s["name"], s["start"][:16]))
                except Exception as err:
                    print("unreadable", s["name"], repr(err)[:80], flush=True)
                if os.path.exists(wr.path_of(s)):
                    os.remove(wr.path_of(s))
            if not recs:
                continue
            rec = {}
            for c in (0, 1):
                parts = [r[c] for r in recs if c in r]
                if parts:
                    ns = min(q["amp"].shape[1] for q in parts)
                    rec[c] = dict(dt=parts[0]["dt"], amp=np.concatenate([q["amp"][:, :ns] for q in parts]),
                                  **{k: np.concatenate([q[k] for q in parts]) for k in ("t", "x", "y", "hdg", "alt")})
            got, cov = returns(rec, e, n)
            label = "%s-%s" % (run[0]["name"][4:11], run[-1]["name"][4:11])
            for o in got:
                o.update(file=label, dive=run[0]["dive"], when=run[0]["start"][:16])
            allr += got
            covers.append(cov)
            print(run[0]["dive"], label, "%d returns" % len(got), flush=True)
        np.savez_compressed(cache, allr=np.array(allr, dtype=object), covers=np.array(covers, dtype=object), files=np.array(files))
    # how many passes (dive and file) covered each 25 m of the circle
    seen = {}
    for cov in covers:
        for a, b in {(int(a), int(b)) for a, b in cov}:
            seen[(a, b)] = seen.get((a, b), 0) + 1
    twice = sum(v >= 2 for v in seen.values()) * 625.0 / 1e6
    once = len(seen) * 625.0 / 1e6
    # one object per 45 m
    objs = []
    for o in sorted(allr, key=lambda o: -o["peak"]):
        for ob in objs:
            if np.hypot(o["x"] - ob["x"], o["y"] - ob["y"]) <= 45.0:
                ob["looks"].append(o)
                break
        else:
            objs.append(dict(x=o["x"], y=o["y"], looks=[o]))
    rows = []
    for ob in objs:
        L = ob["looks"]
        passes = {(o["file"], o["side"]) for o in L}
        d = float(np.hypot(ob["x"] - e, ob["y"] - n))
        brg = float(np.degrees(np.arctan2(ob["x"] - e, ob["y"] - n)) % 360)
        lo, la = wr.TO_UTM.transform(ob["x"], ob["y"], direction="INVERSE")
        rows.append(dict(lat=round(la, 5), lon=round(lo, 5), metres_from_the_spot=round(d), bearing=round(brg), passes=len(passes),
                         strongest_x_floor=round(max(o["peak"] for o in L), 1), median_x_floor=round(float(np.median([o["peak"] for o in L])), 1),
                         length_m=round(float(np.median([o["length"] for o in L])), 1), longest_m=round(float(max(o["length"] for o in L)), 1),
                         across_m=round(float(np.median([o["across"] for o in L])), 1),
                         with_shadow=int(sum(o["shadow"] for o in L)), aircraft_sized=bool(6 <= np.median([o["length"] for o in L]) <= 22 and np.median([o["across"] for o in L]) <= 20)))
    rows.sort(key=lambda r: r["metres_from_the_spot"])
    with open(os.path.join(O, "waitt_site_%s.csv" % name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    conf = [r for r in rows if r["passes"] >= 2]
    res = dict(spot=dict(lat=lat, lon=lon), files=len(files), sq_km_covered=round(once, 2), sq_km_covered_by_two_passes_or_more=round(twice, 2),
               hard_returns=len(rows), confirmed_on_two_passes=len(conf), confirmed_per_sq_km=round(len(conf) / twice, 1) if twice > 0.2 else None,
               confirmed_aircraft_sized=sum(r["aircraft_sized"] for r in conf),
               confirmed_within={"%d m" % d: sum(r["metres_from_the_spot"] <= d for r in conf) for d in (50, 150, 300, 500, 800, 1200)},
               confirmed_with_a_shadow_on_most_looks=sum(r["with_shadow"] * 2 > r["passes"] for r in conf),
               confirmed_longer_than_25_m=sum(r["longest_m"] > 25 for r in conf),
               confirmed_stronger_than_the_one_at_the_spot=sum(r["strongest_x_floor"] > conf[0]["strongest_x_floor"] for r in conf[1:]) if conf and conf[0]["metres_from_the_spot"] <= 50 else None,
               the_one_at_the_spot=conf[0] if conf and conf[0]["metres_from_the_spot"] <= 50 else None, nearest_confirmed=conf[:12])
    json.dump(res, open(os.path.join(O, "waitt_site_%s.json" % name), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "nearest_confirmed"}))
    for r in conf[:14]:
        print("  ", r)
    fig, ax = plt.subplots(figsize=(9.5, 9))
    cx = np.array([k[0] for k in seen]) * 25.0
    cy = np.array([k[1] for k in seen]) * 25.0
    cv = np.array(list(seen.values()))
    ax.scatter(cx, cy, c=np.minimum(cv, 4), cmap="Greys", s=5, vmin=0, vmax=8, marker="s", lw=0)
    for r_, col, lab in ((rows, "tab:orange", "one pass only"), (conf, "tab:red", "two passes or more")):
        dx = [r["metres_from_the_spot"] * np.sin(np.radians(r["bearing"])) for r in r_ if (r["passes"] >= 2) == (col == "tab:red")]
        dy = [r["metres_from_the_spot"] * np.cos(np.radians(r["bearing"])) for r in r_ if (r["passes"] >= 2) == (col == "tab:red")]
        sz = [8 + 6 * min(r["strongest_x_floor"], 30) for r in r_ if (r["passes"] >= 2) == (col == "tab:red")]
        ax.scatter(dx, dy, s=sz, facecolors="none" if col == "tab:orange" else col, edgecolors=col, lw=0.7, alpha=0.8, label="hard return seen on " + lab)
    ax.plot(0, 0, "+", color="tab:blue", ms=22, mew=1.5, label="the spot")
    ax.add_patch(plt.Circle((0, 0), REACH, fill=False, color="0.4", lw=0.6))
    ax.set_xlim(-REACH - 50, REACH + 50)
    ax.set_ylim(-REACH - 50, REACH + 50)
    ax.set_aspect("equal")
    ax.set_xlabel("m east")
    ax.set_ylabel("m north")
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("Hard returns (5 times the floor or more) within 1.2 km of %.5fN %.5fW in the raw records\ngrey: ground covered, darker where more passes saw it; circle size: strength.  Data: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US" % (lat, -lon), fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_site_%s.png" % name), dpi=110)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    main()
