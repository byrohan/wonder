"""Does rough ground hide an aircraft in the raw records too, or only in the public pictures?

waitt_hide.py found that a scan of the 8-bit images cannot pick an aircraft-sized return out of rough
ground.  The analysts of 2009 worked from the raw records, which keep the full range of the echo.  This
script goes to those records.  It takes a sample of raw files over the smoothest ground and a sample over
the roughest, and measures in each:

  the floor      the typical echo at each range.  If rock returns several times what sediment does, a hard
                 object stands that much less above it;
  the clutter    how many compact returns per square kilometre are as strong as the contacts confirmed on
                 smooth ground, both against the local floor and against the sediment floor (that is, in
                 absolute terms: how many things echo as loudly as the confirmed contacts do).

    python3 waitt_clutter.py fetch     # about 1.3 GB of raw files from MGDS, a few at a time; each is deleted once read
    python3 waitt_clutter.py           # writes out/waitt_clutter.json and out/waitt_clutter.png
"""
import json
import os
import sys
import warnings

import numpy as np
from scipy import ndimage

import waitt_raw as wr

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
C = os.path.join(wr.D, "clutter")
N_EACH = 24
STEP, GMIN, GMAX = 0.5, 75.0, 550.0
LEVELS = (3.0, 5.0, 9.0)          # times the floor; the confirmed contacts of waitt_contacts.py are 5 to 9 times it


def roughness_grid():
    h = np.load(os.path.join(O, "waitt_hide.npz"))
    ie, in_ = (h["east_m"] // 128).astype(int), (h["north_m"] // 128).astype(int)
    e0, n0 = ie.min(), in_.min()
    g = np.full((in_.max() - n0 + 1, ie.max() - e0 + 1), np.nan, np.float32)
    g[in_ - n0, ie - e0] = h["roughness"]
    return g, e0, n0


def choose():
    """Raw files whose swath lies wholly on the smoothest ground, and wholly on the roughest."""
    g, e0, n0 = roughness_grid()
    rng = np.random.default_rng(1937)
    rows = []
    for s in wr.segments():
        dx, dy = s["x1"] - s["x0"], s["y1"] - s["y0"]
        L = np.hypot(dx, dy)
        if not 900 < L < 1400:
            continue
        t = np.linspace(0.05, 0.95, 8)[:, None]
        off = np.array([-450, -300, -150, 150, 300, 450])[None, :]
        px = s["x0"] + t * dx + off * dy / L
        py = s["y0"] + t * dy - off * dx / L
        iy, ix = (py // 128).astype(int) - n0, (px // 128).astype(int) - e0
        ok = (iy >= 0) & (iy < g.shape[0]) & (ix >= 0) & (ix < g.shape[1])
        v = np.full(px.shape, np.nan)
        v[ok] = g[iy[ok], ix[ok]]
        if np.isfinite(v).mean() < 0.9:
            continue
        rows.append((float(np.nanmean(v)), float(np.nanmin(v)), float(np.nanmax(v)), s))
    smooth = [r for r in rows if r[0] < 7 and r[2] < 14]          # mean, and the roughest of the 48 points sampled
    rough = [r for r in rows if r[0] > 25 and r[1] > 12]          # mean, and the smoothest of them
    # the two vehicles and their dives need not share a gain, so the samples are drawn in equal numbers from
    # the same dives: only dives that crossed both kinds of ground are used
    both = sorted({r[3]["dive"] for r in smooth} & {r[3]["dive"] for r in rough})
    out = dict(smooth=[], rough=[])
    per = 1
    for d in both:
        a, b = [r for r in smooth if r[3]["dive"] == d], [r for r in rough if r[3]["dive"] == d]
        k = min(per, len(a), len(b))
        out["smooth"] += [a[i] for i in rng.choice(len(a), k, replace=False)]
        out["rough"] += [b[i] for i in rng.choice(len(b), k, replace=False)]
    return out, len(smooth), len(rough), len(rows)


def strip(r, c_sound=1500.0):
    """One channel of one file as ground range (columns, STEP metres) by ping (rows), in the record's own units."""
    g = np.arange(GMIN, GMAX, STEP)
    ds = c_sound / 2.0 * r["dt"]
    img = np.zeros((len(r["x"]), len(g)), np.float32)
    for p in range(len(r["x"])):
        edges = np.hypot(np.append(g, g[-1] + STEP), r["alt"][p]) / ds
        csum = np.concatenate([[0.0], np.cumsum(r["amp"][p], dtype=np.float64)])
        lo = np.clip(edges[:-1].astype(int), 0, len(csum) - 1)
        hi = np.clip(np.maximum(edges[1:].astype(int), lo + 1), 0, len(csum) - 1)
        img[p] = (csum[hi] - csum[lo]) / np.maximum(hi - lo, 1)
    return img


def fetch():
    os.makedirs(C, exist_ok=True)
    wr.J = wr.J + "_clutter"
    sets, *_ = choose()
    for kind, rr in sets.items():
        for mean, lo, hi, s in rr:
            out = os.path.join(C, "%s_%s_%s_%s.npz" % (kind, s["dive"], s["cruise"], s["name"][:-4]))
            if os.path.exists(out):
                continue
            got = wr.fetch([s])
            if not got:
                continue
            try:
                rec = wr.read_jsf(wr.path_of(s))
                keep = {}
                for c, r in rec.items():
                    sp = float(np.median(np.hypot(np.diff(r["x"]), np.diff(r["y"]))))
                    if sp < 0.5 or abs(np.median(r["alt"]) - 60) > 25:
                        continue
                    keep["img%d" % c] = strip(r)
                    keep["sp%d" % c] = sp
                    keep["alt%d" % c] = float(np.median(r["alt"]))
                np.savez_compressed(out, roughness=mean, **keep)
                print(kind, s["cruise"], s["name"], "roughness %.0f" % mean, "channels", [k for k in keep if k.startswith("img")], flush=True)
            except Exception as err:
                print("unreadable", s["name"], repr(err)[:80], flush=True)
            if os.path.exists(wr.path_of(s)):
                os.remove(wr.path_of(s))


def blobs(rel, sp, level):
    """Compact returns at least `level` times the floor: 4 to 25 m along the track (before the beam's width is
    taken off), no more than 12 m across; and how many of them throw a shadow.  The echo is averaged over 4 m of
    range, and each ping is then replaced by the weaker of itself and the next one, so that a spike in a single
    ping (the other vehicle's sonar, a navigation ping) counts for nothing."""
    sm = ndimage.uniform_filter1d(rel, int(4.0 / STEP), axis=1)
    sm = np.minimum(sm[:-1], sm[1:])
    lab, n = ndimage.label(sm >= level)
    count = shadow = 0
    for i, (ys, xs) in enumerate(ndimage.find_objects(lab)):
        along, across = (ys.stop - ys.start + 1) * sp, (xs.stop - xs.start) * STEP
        if not (4.0 <= along <= 25.0 and across <= 12.0):
            continue
        count += 1
        far = rel[ys, xs.stop + 4:xs.stop + 24]                # 2 to 12 m beyond the far edge
        if far.size and np.median(far) < 0.5:
            shadow += 1
    return count, shadow


def main():
    import glob
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = np.arange(GMIN, GMAX, STEP)
    data = {"smooth": [], "rough": []}
    for f in sorted(glob.glob(os.path.join(C, "*.npz"))):
        z = np.load(f)
        kind, dive = os.path.basename(f).split("_")[:2]
        for c in (0, 1):
            if "img%d" % c in z.files:
                data[kind].append(dict(img=z["img%d" % c], sp=float(z["sp%d" % c]), name=os.path.basename(f)[:-4] + ("_port" if c == 0 else "_stbd"),
                                       rough=float(z["roughness"]), key=(dive, c)))
    # the sediment floor at each range, for each dive and side, from that dive's own smooth file
    ref = {d["key"]: ndimage.uniform_filter1d(np.median(d["img"], axis=0), 41) for d in data["smooth"]}
    for k in data:
        data[k] = [d for d in data[k] if d["key"] in ref]
    res = dict(dives=len({d["key"][0] for d in data["rough"]}), channels={k: len(v) for k, v in data.items()}, levels=list(LEVELS))
    floors = {k: np.array([np.median(d["img"], axis=0) / ref[d["key"]] for d in v]) for k, v in data.items()}
    ratio = {k: np.median(v, axis=1) for k, v in floors.items()}           # each channel's floor against the sediment floor of its dive
    res["floor_against_sediment"] = {k: dict(median=round(float(np.median(v)), 2), p10=round(float(np.percentile(v, 10)), 2),
                                             p90=round(float(np.percentile(v, 90)), 2)) for k, v in ratio.items()}
    out = {}
    for kind, v in data.items():
        area = 0.0
        cnt = {("local", L): [0, 0] for L in LEVELS}
        cnt.update({("sediment", L): [0, 0] for L in LEVELS})
        spread, over, dark = [], {L: 0.0 for L in LEVELS}, 0.0
        for d in v:
            img, sp = d["img"], d["sp"]
            area += img.shape[0] * sp * (GMAX - GMIN) / 1e6
            local = img / np.maximum(ndimage.uniform_filter1d(np.median(img, axis=0), 41), 1e-9)
            absol = img / ref[d["key"]]
            sm = ndimage.uniform_filter1d(absol, int(4.0 / STEP), axis=1)
            sm = np.minimum(sm[:-1], sm[1:])
            spread.append(float(np.std(np.log10(np.clip(sm, 1e-3, None)))))
            # ground in acoustic shadow: under a third of the sediment floor over 10 m of range and 3 pings
            dark += float((ndimage.uniform_filter(absol, (3, int(10.0 / STEP))) < 1 / 3.0).mean()) / len(v)
            for L in LEVELS:
                over[L] += float((sm >= L).mean()) / len(v)
                for key, im in (("local", local), ("sediment", absol)):
                    a_, b_ = blobs(im, sp, L)
                    cnt[(key, L)][0] += a_
                    cnt[(key, L)][1] += b_
        out[kind] = dict(sq_km=round(area, 2), spread_of_the_echo_log10=round(float(np.median(spread)), 3),
                         share_of_ground_in_shadow=round(dark, 4),
                         share_of_ground_at_least={"%g times the sediment floor" % L: round(over[L], 5) for L in LEVELS},
                         per_sq_km={"%s floor, %g times" % (key, L): dict(all=round(c[0] / area, 2), with_shadow=round(c[1] / area, 2)) for (key, L), c in cnt.items()})
        print(kind, json.dumps(out[kind]))
    res.update(out)
    # how often a window the size waitt_contacts.py searches (120 m square) holds a return of a given strength
    # by chance, measured as that script measures it (5 m by 4 m mean, against the floor at that range)
    res["windows_120m_with_a_return_at_least"] = {}
    for kind, v in data.items():
        hit, n = {L: 0 for L in (3, 4, 5, 6)}, 0
        for d in v:
            rel = d["img"] / np.maximum(ndimage.uniform_filter1d(np.median(d["img"], axis=0), 41), 1e-9)
            sm = ndimage.uniform_filter(rel, size=(max(int(round(5.0 / d["sp"])), 1), int(4.0 / STEP)))
            hy, hx = int(120 / d["sp"]), int(120 / STEP)
            for y in range(0, sm.shape[0] - hy, hy):
                for x in range(0, sm.shape[1] - hx, hx):
                    m = sm[y:y + hy, x:x + hx].max()
                    n += 1
                    for L in hit:
                        hit[L] += int(m >= L)
        res["windows_120m_with_a_return_at_least"][kind] = dict(windows=n, **{str(L): round(h / n, 4) for L, h in hit.items()})
    print(json.dumps(res["windows_120m_with_a_return_at_least"]))
    json.dump(res, open(os.path.join(O, "waitt_clutter.json"), "w"), indent=1)
    print(json.dumps(res["floor_against_sediment"]))
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    for k, col in (("smooth", "tab:blue"), ("rough", "tab:red")):
        for fl in floors[k]:
            ax[0, 0].plot(g, fl, color=col, lw=0.4, alpha=0.5)
        ax[0, 0].plot([], [], color=col, label="%s ground (%d channels)" % (k, len(floors[k])))
    ax[0, 0].set_yscale("log")
    ax[0, 0].set_xlabel("ground range, m")
    ax[0, 0].set_ylabel("typical echo, as a multiple of the sediment floor")
    ax[0, 0].legend()
    ax[0, 0].set_title("the floor: how strongly the ground itself returns")
    w = 0.38
    for j, (k, col) in enumerate((("smooth", "tab:blue"), ("rough", "tab:red"))):
        vals = [out[k]["per_sq_km"]["sediment floor, %g times" % L]["all"] for L in LEVELS]
        ax[0, 1].bar(np.arange(len(LEVELS)) + (j - 0.5) * w, vals, w, color=col, label=k)
    ax[0, 1].set_xticks(range(len(LEVELS)))
    ax[0, 1].set_xticklabels(["%g times the\nsediment floor" % L for L in LEVELS])
    ax[0, 1].set_yscale("log")
    ax[0, 1].set_ylabel("aircraft-sized returns per sq km")
    ax[0, 1].legend()
    ax[0, 1].set_title("the clutter: returns as loud as the confirmed contacts")
    for j, k in enumerate(("smooth", "rough")):
        if data[k]:
            d = data[k][len(data[k]) // 2]
            img, sp, name, rgh = d["img"], d["sp"], d["name"], d["rough"]
            ax[1, j].imshow(img / ref[d["key"]], cmap="gray_r", vmin=0.3, vmax=6.0, aspect="auto", extent=[GMIN, GMAX, img.shape[0] * sp, 0], interpolation="nearest")
            ax[1, j].set_title("%s ground: %s (roughness %.0f)\nshade: echo as a multiple of the sediment floor, white 0.3, black 6" % (k, name, rgh), fontsize=9)
            ax[1, j].set_xlabel("ground range, m")
            ax[1, j].set_ylabel("m along the track")
    fig.suptitle("Raw side-scan records of the Waitt 2009 survey over smooth and over rough ground. Data: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_clutter.png"), dpi=100)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "fetch":
        fetch()
    else:
        main()
