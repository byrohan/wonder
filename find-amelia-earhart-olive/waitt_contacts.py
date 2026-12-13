#!/usr/bin/env python3
"""Check the scan's best candidates against the raw side-scan records, pass by pass.

waitt_scan.py lists compact returns with a shadow in the 1 m mosaics. A mosaic is one processed picture; the
raw records hold every pass separately at 6 cm across the track. For each of the best N candidates this
script fetches the raw files whose tracks pass it (waitt_raw.py), and in each pass that holds the spot at
75 to 560 m to the side measures the strongest compact return within 60 m: how many times the floor, its
length and width, and the height its shadow implies. A candidate is

  real      when two or more passes show a return of at least 3 times the floor (an object on the seabed,
            not a fault of one record)
  one look  when only one pass holds the spot at a good range and shows it
  gone      when the passes that should show it do not (a fault of the record or of the mosaic)

and it is called aircraft-sized when real, 6 to 22 m long and 0.5 to 4.5 m high in at least one pass. A
Lockheed 10E is 11.8 m long with a 16.8 m span and stands 3.1 m to the top of its fins.

None of this identifies anything: boulders, outcrops and lost cargo give the same numbers. The expedition's
own analysts worked from these records in 2009 and reported no aircraft.

Usage: python3 waitt_contacts.py [N]        (default 60; about 22 MB of raw data per pass, fetched and removed)
Writes out/waitt_contacts.csv and out/waitt_contacts.png (the real, aircraft-sized ones, every pass).
"""
import csv
import os
import sys
import warnings

import numpy as np

import waitt_raw as wr
import waitt_scan

warnings.filterwarnings("ignore")
H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
C = os.path.join(H, "data", "mgds", "contacts")
GOOD = (75.0, 560.0)


def candidates(n):
    rows = sorted((r for r in csv.DictReader(open(os.path.join(O, "waitt_candidates_all.csv"))) if waitt_scan.solid(r)), key=lambda r: -float(r["score"]))
    out = []
    for r in rows:
        e, nn = float(r["utm_e"]), float(r["utm_n"])
        if all(np.hypot(e - float(q["utm_e"]), nn - float(q["utm_n"])) > 80 for q in out):       # one object can sit in two mosaics
            out.append(r)
        if len(out) == n:
            break
    return out


SOUTH = 0.68        # degrees north: everything south of this was flown before 13 March 2009


def check(r, segs, keep=False):
    e, n = float(r["utm_e"]), float(r["utm_n"])
    found = wr.fetch([s for s in wr.near(e, n, segs=segs) if 40 <= s["dist"] <= 590][:5])       # passes straight over it show nothing useful
    passes = []
    for s in found:
        try:
            p = wr.patch(wr.read_jsf(wr.path_of(s)), e, n, half=90.0, step=0.25)
        except Exception:
            p = None
        if p is not None and p["ground_range"] < 600 and p["ping_spacing"] > 0.3:      # a frozen position (0 m between pings) cannot be measured
            m = wr.measure(p) or {}
            passes.append(dict(file=s["name"], cruise=s["cruise"], dive=s["dive"], when=s["start"][:16], side=p["side"], range_m=round(p["ground_range"]),
                               alt_m=round(p["alt"], 1), good=GOOD[0] <= p["ground_range"] <= GOOD[1], img=p["img"], row0=p["row0"], sp=p["ping_spacing"],
                               g_first=p["g_first"], **{k: m.get(k, 0.0) for k in ("peak", "along", "across", "length", "width", "shadow", "height", "pings")}))
        if not keep and os.path.exists(wr.path_of(s)):
            os.remove(wr.path_of(s))
    return passes


def verdict(passes):
    good = [p for p in passes if p["good"]]
    seen = [p for p in good if p["peak"] >= 3.0]
    if len(seen) >= 2:
        v = "real"
    elif len(seen) == 1 and len(good) == 1:
        v = "one look"
    elif len(seen) == 1:
        v = "one of %d" % len(good)
    elif not good:
        v = "no good pass"
    else:
        v = "gone"
    sized = v == "real" and any(6 <= p["length"] <= 22 and 0.5 <= p["height"] <= 4.5 for p in seen)
    return v, sized, good, seen


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    os.makedirs(C, exist_ok=True)
    segs = wr.segments()
    south = "south" in sys.argv                # beyond the first 320, only the ground flown before the first second look (section 66)
    wanted = lambda k, r: k < 320 or not south or float(r["lat"]) < SOUTH
    if len(sys.argv) > 2 and "/" in sys.argv[2]:      # "i/n": fill the cache for every n-th candidate only, so that copies can share the work
        i, m = (int(v) for v in sys.argv[2].split("/"))
        wr.J = wr.J + "_%d" % i               # each copy keeps its raw files apart
        for k, r in enumerate(candidates(n)):
            cache = os.path.join(C, "%s_%s_%s.npz" % (r["block"], r["col"], r["row"]))
            if k % m == i and not os.path.exists(cache) and wanted(k, r):
                passes = check(r, segs)
                np.savez_compressed(cache + ".part.npz", passes=np.array(passes, dtype=object))
                os.replace(cache + ".part.npz", cache)
                print(k + 1, r["block"], r["lat"], r["lon"], verdict(passes)[:2], flush=True)
        return
    rows, keepers, reals = [], [], []
    every = [q for q in csv.DictReader(open(os.path.join(O, "waitt_candidates_all.csv"))) if waitt_scan.solid(q)]
    ae, an = np.array([float(q["utm_e"]) for q in every]), np.array([float(q["utm_n"]) for q in every])
    for k, r in enumerate(candidates(n)):
        if not wanted(k, r):
            continue
        cache = os.path.join(C, "%s_%s_%s.npz" % (r["block"], r["col"], r["row"]))
        if os.path.exists(cache):
            passes = list(np.load(cache, allow_pickle=True)["passes"])
        else:
            passes = check(r, segs)
            np.savez_compressed(cache, passes=np.array(passes, dtype=object))
        v, sized, good, seen = verdict(passes)
        best = max(seen, key=lambda p: p["peak"]) if seen else None
        row = dict(rank=k + 1, block=r["block"], lat=r["lat"], lon=r["lon"], utm_e=r["utm_e"], utm_n=r["utm_n"], scan_score=r["score"],
                   passes=len(passes), good_passes=len(good), passes_showing_it=len(seen), verdict=v, aircraft_sized=int(sized),
                   peak_x_floor=round(best["peak"], 1) if best else "", length_m=round(best["length"], 1) if best else "",
                   width_m=round(best["width"], 1) if best else "", shadow_m=round(best["shadow"], 1) if best else "",
                   height_m=round(best["height"], 1) if best else "", range_m=best["range_m"] if best else "",
                   lengths_all_m=" ".join("%.0f" % p["length"] for p in seen), heights_all_m=" ".join("%.1f" % p["height"] for p in seen),
                   dives_showing_it=len({p["dive"] for p in seen}),
                   on_the_500m_join=int(any(abs(p["range_m"] - 500) <= 12 for p in passes)),
                   peaks_at_good_range=" ".join("%.1f" % p["peak"] for p in good),
                   other_candidates_within_2km=int((np.hypot(ae - float(r["utm_e"]), an - float(r["utm_n"])) < 2000).sum()) - 1,
                   files=" ".join("%s/%s" % (p["cruise"], p["file"]) for p in passes))
        rows.append(row)
        if sized:
            keepers.append((row, seen))
        if v == "real":
            reals.append((row, seen))
        print("#%-3d %-24s %s %s  %-12s %s  %s" % (k + 1, r["block"][6:30], r["lat"], r["lon"], v, "AIRCRAFT-SIZED" if sized else "",
                                                  " | ".join("%dm: %.1fx %.0fx%.0fm h%.1f" % (p["range_m"], p["peak"], p["length"], p["width"], p["height"]) for p in good)), flush=True)
        with open(os.path.join(O, "waitt_contacts.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    import collections
    import json
    print(collections.Counter(r["verdict"] for r in rows), "aircraft-sized:", sum(r["aircraft_sized"] for r in rows))
    # the mosaics were cut at 500 m of range: how many of the candidates no pass shows sit on that join
    gone = [r for r in rows if r["verdict"] == "gone"]
    summary = dict(checked=len(rows), verdicts=dict(collections.Counter(r["verdict"] for r in rows)), aircraft_sized=sum(r["aircraft_sized"] for r in rows),
                   not_shown_and_on_the_500m_join=sum(r["on_the_500m_join"] for r in gone), not_shown=len(gone))
    # what chance alone would do, from windows of the same size with no candidate in them (waitt_clutter.py)
    cl = os.path.join(O, "waitt_clutter.json")
    if os.path.exists(cl):
        q = json.load(open(cl))["windows_120m_with_a_return_at_least"]["smooth"]["3"]
        n_good = [r["good_passes"] for r in rows]
        summary["chance"] = dict(rate_per_pass=q, confirmed_expected=round(sum(1 - (1 - q) ** n - n * q * (1 - q) ** (n - 1) for n in n_good if n >= 2), 1),
                                 shown_once_expected=round(sum(n * q * (1 - q) ** (n - 1) for n in n_good), 1),
                                 confirmed=sum(r["passes_showing_it"] >= 2 for r in rows), shown_once=sum(r["passes_showing_it"] == 1 for r in rows))
    so = [r for r in rows if float(r["lat"]) < SOUTH]
    summary["south_of_%.2fN" % SOUTH] = dict(checked=len(so), confirmed=sum(r["verdict"] == "real" for r in so), aircraft_sized=sum(r["aircraft_sized"] for r in so))
    json.dump(summary, open(os.path.join(O, "waitt_contacts.json"), "w"), indent=1)
    print(json.dumps(summary))
    figure(keepers)
    profiles(keepers)
    figure(reals[:36], name="waitt_contacts_all.png", title="every contact seen in two or more passes (the first 36)")


def profiles(keepers):
    """Ping by ping through each aircraft-sized contact: the strongest echo (1 m of range), how much range the
    echo covers, and the height its shadow implies.  An object that stands up shadows every ping across it."""
    from scipy import ndimage
    rows = []
    for row, seen in keepers:
        for p in seen:
            f = np.where(np.isfinite(p["img"]), p["img"], 1.0)
            fine = ndimage.uniform_filter1d(f, 4, axis=1)
            low = ndimage.uniform_filter1d(f, 6, axis=1) < 0.6
            sm = ndimage.uniform_filter(f, (3, 16))
            j, i = np.unravel_index(np.argmax(sm), sm.shape)
            c0 = max(i - 60, 0)
            for y in range(max(j - 12, 0), min(j + 13, f.shape[0])):
                strong = np.nonzero(fine[y, c0:i + 60] > 3.0)[0]
                if len(strong) == 0:
                    continue
                a, b = strong.min() + c0, strong.max() + c0
                seg = low[y, b + 1:b + 1 + 480]
                sh = 0.0
                if seg[:12].any():
                    st = int(np.argmax(seg[:12]))
                    rest = seg[st:]
                    sh = (st + (int(np.argmax(~rest)) if (~rest).any() else len(rest))) * 0.25
                g = p["g_first"] + b * 0.25
                rows.append(dict(rank=row["rank"], lat=row["lat"], lon=row["lon"], dive=p["dive"], file=p["file"], range_m=p["range_m"], along_track_m=round((y - j) * p["sp"], 1),
                                 strongest_x_floor=round(float(fine[y, c0:i + 60].max()), 1), echo_range_extent_m=round((b - a + 1) * 0.25, 1), shadow_m=round(sh, 1),
                                 height_m=round(sh * p["alt_m"] / (g + sh), 1) if sh > 0 else 0.0))
    if rows:
        with open(os.path.join(O, "waitt_contacts_profiles.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


def figure(keepers, name="waitt_contacts.png", zoom=35.0, title="contacts seen in two or more passes and of an aircraft's size"):
    if not keepers:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ncol = max(len(seen) for _, seen in keepers)
    fig, axes = plt.subplots(len(keepers), ncol, figsize=(4.2 * ncol, 4.1 * len(keepers)), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for i, (row, seen) in enumerate(keepers):
        for j, p in enumerate(sorted(seen, key=lambda p: p["range_m"])):
            ax = axes[i, j]
            ax.axis("on")
            img = p["img"]
            x0 = p["g_first"] - p["range_m"]
            ax.imshow(img, cmap="gray_r", vmin=0.3, vmax=4.0, aspect="auto", interpolation="nearest",
                      extent=[x0, x0 + img.shape[1] * 0.25, (img.shape[0] - p["row0"]) * p["sp"], -p["row0"] * p["sp"]])
            ax.set_xlim(p["across"] - zoom, p["across"] + zoom)
            ax.set_ylim(p["along"] + zoom, p["along"] - zoom)
            ax.set_title("#%d  %sN %sW\n%s %s, %s side at %d m: %.0fx floor,\n%.0f m long, %.0f m across, height %.1f m" % (
                row["rank"], row["lat"], str(row["lon"]).lstrip("-"), p["cruise"], p["file"][:-4], p["side"], p["range_m"], p["peak"], p["length"], p["width"],
                p["height"]), fontsize=7)
            ax.tick_params(labelsize=6)
    fig.suptitle("Waitt 2009 raw side-scan: " + title + ". 70 m squares, range increases to the right,\n"
                 "dark is a strong return, white a shadow. Not identifications. Data: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, name), dpi=95)
    plt.close(fig)


if __name__ == "__main__":
    main()
