"""How findable was an Electra in the raw records, on sediment and on rock?

waitt_hide.py planted aircraft shapes in the public 8-bit pictures.  The 2009 analysts had the raw records.
This script plants in those: the raw strips kept by waitt_clutter.py (one file over smooth ground and one over
rough ground from each of 30 dives, full range of the echo, 0.5 m of ground range by one ping).

The planted object is a Lockheed 10E lying flat and whole: fuselage 11.8 m, span 16.8 m, two engines, twin
fins, 0.7 to 1.9 m high.  For every ping the script works out which part of the beam the aircraft fills,
gives that part an echo K times the sediment floor (the confirmed hard contacts of waitt_contacts.py are 5
to 24 times it), and puts the ground behind it in acoustic shadow as far as the vehicle's height and the
part's height say.  Heading and place are random.  A second shape is the centre section alone (fuselage
forward of the tail and the two engines), for an aircraft that broke up.

The detector is what the eye does with a side-scan picture: something bright with something dark behind it,
at the size of an aircraft, that stands out from the ground around it.  It runs over the strip before planting (every peak there is a false alarm) and
after (is there a peak at the planted spot).  The result is a curve: the share of planted aircraft found
against false alarms per square kilometre.

Ground between the two extremes is sampled too (roughness 7 to 12, 12 to 18, 18 to 25 on the scale of
waitt_hide.py), from the same dives, so that the share found can be read at every roughness.

    python3 waitt_plant.py fetch  # 42 more raw files, about 1 GB, fetched one at a time and deleted once read
    python3 waitt_plant.py        # needs data/mgds/clutter (waitt_clutter.py fetch) too; writes out/waitt_plant.json and .png
"""
import glob
import json
import os
import sys
import warnings

import numpy as np
from scipy import ndimage

import waitt_raw as wr
import waitt_clutter as wc
from waitt_clutter import C, GMAX, GMIN, STEP

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
DA = 0.25                     # m: fine step along the track when working out what each ping sees
NOISE = 0.15                  # the echo in an acoustic shadow, as a multiple of the sediment floor
SPECKLE = 0.4                 # log-normal sigma of the planted echo from cell to cell
KS = (5.0, 10.0, 20.0, 50.0)
PER_STRIP = 24
RATES = (3.0, 1.0, 0.3, 0.1)  # false alarms per sq km at which the share found is read
P = os.path.join(wr.D, "plant")
MID = ((7.0, 12.0), (12.0, 18.0), (18.0, 25.0))
N_MID = 14


def choose_mid():
    """Raw files over ground of middling roughness, from the dives waitt_clutter.py sampled (their sediment
    floor is known)."""
    g, e0, n0 = wc.roughness_grid()
    dives = {os.path.basename(f).split("_")[1] for f in glob.glob(os.path.join(C, "smooth_*.npz"))}
    rng = np.random.default_rng(1937)
    out = {}
    for lo, hi in MID:
        rows = []
        for s in wr.segments():
            if s["dive"] not in dives:
                continue
            dx, dy = s["x1"] - s["x0"], s["y1"] - s["y0"]
            L = np.hypot(dx, dy)
            if not 900 < L < 1400:
                continue
            t = np.linspace(0.05, 0.95, 8)[:, None]
            off = np.array([-450, -300, -150, 150, 300, 450])[None, :]
            px, py = s["x0"] + t * dx + off * dy / L, s["y0"] + t * dy - off * dx / L
            iy, ix = (py // 128).astype(int) - n0, (px // 128).astype(int) - e0
            ok = (iy >= 0) & (iy < g.shape[0]) & (ix >= 0) & (ix < g.shape[1])
            v = np.full(px.shape, np.nan)
            v[ok] = g[iy[ok], ix[ok]]
            if np.isfinite(v).mean() < 0.9:
                continue
            if lo <= np.nanmean(v) < hi and np.nanmin(v) > lo - 6 and np.nanmax(v) < hi + 12:
                rows.append((float(np.nanmean(v)), s))
        pick = rng.choice(len(rows), min(N_MID, len(rows)), replace=False)
        out["%g to %g" % (lo, hi)] = [rows[i] for i in pick]
    return out


def fetch():
    os.makedirs(P, exist_ok=True)
    wr.J = wr.J + "_plant"
    for kind, rr in choose_mid().items():
        for mean, s in rr:
            out = os.path.join(P, "%s_%s_%s_%s.npz" % (kind.replace(" ", ""), s["dive"], s["cruise"], s["name"][:-4]))
            if os.path.exists(out):
                continue
            if not wr.fetch([s]):
                continue
            try:
                keep = {}
                for c, r in wr.read_jsf(wr.path_of(s)).items():
                    sp = float(np.median(np.hypot(np.diff(r["x"]), np.diff(r["y"]))))
                    if sp < 0.5 or abs(np.median(r["alt"]) - 60) > 25:
                        continue
                    keep["img%d" % c], keep["sp%d" % c], keep["alt%d" % c] = wc.strip(r), sp, float(np.median(r["alt"]))
                np.savez_compressed(out, roughness=mean, **keep)
                print(kind, s["cruise"], s["name"], "roughness %.0f" % mean, flush=True)
            except Exception as err:
                print("unreadable", s["name"], repr(err)[:80], flush=True)
            if os.path.exists(wr.path_of(s)):
                os.remove(wr.path_of(s))


def height(u, v, whole=True):
    """Height in metres of a Lockheed 10E lying on its belly, at u metres forward of the wing's trailing edge
    root and v metres to the side."""
    a = np.abs(v)
    h = np.zeros_like(u)
    h = np.where((a < 0.75) & (u > -1.0) & (u < 6.6), 1.6, h)                          # fuselage, cabin and nose
    h = np.where((a < 2.2) & (u > 2.4) & (u < 5.0) & (a > 1.5), 1.4, h)                # engines inboard on the wing
    h = np.where((a < 3.0) & (u > 1.0 + 0.08 * a) & (u < 3.8 - 0.05 * a), np.maximum(h, 0.7), h)   # centre section of the wing
    if whole:
        h = np.where((a < 8.4) & (u > 1.0 + 0.08 * a) & (u < 3.8 - 0.05 * a), np.maximum(h, 0.7), h)   # wing
        h = np.where((a < 0.6) & (u > -5.2) & (u <= -1.0), 1.2, h)                     # rear fuselage
        h = np.where((a < 2.7) & (u > -5.2) & (u < -4.0), np.maximum(h, 1.0), h)       # tailplane
        h = np.where((a > 2.3) & (a < 2.7) & (u > -5.4) & (u < -3.8), 1.9, h)          # twin fins
    return h


def plant(img, ref, sp, alt, pc, gc, theta, K, rng, whole=True):
    """Put the aircraft into the strip at ping pc, range cell gc, heading theta.  Returns nothing; changes img."""
    na, ng = int(20.0 / DA), int(20.0 / STEP)
    a = (np.arange(na) - na / 2 + 0.5) * DA
    g = (np.arange(ng) - ng / 2 + 0.5) * STEP
    A, G = np.meshgrid(a, g, indexing="ij")
    c, s = np.cos(theta), np.sin(theta)
    hh = height(A * c + G * s + 0.7, -A * s + G * c, whole)          # the aircraft's middle is 0.7 m forward of the origin used above
    far = int(40.0 / STEP)
    gabs = GMIN + (gc + np.arange(-ng // 2, ng // 2 + far) + 0.5) * STEP
    hx = np.concatenate([hh, np.zeros((na, far))], axis=1)
    echo = hx > 0
    reach = np.where(echo, gabs[None, :] * alt / np.maximum(alt - hx, 1.0), 0.0)
    shadow = (gabs[None, :] <= np.maximum.accumulate(reach, axis=1)) & ~echo
    g0 = gc - ng // 2
    cols = np.arange(g0, g0 + ng + far)
    ok = (cols >= 0) & (cols < img.shape[1])
    slant = float(np.hypot(GMIN + gc * STEP, alt))
    w = max(wr.BEAM * slant, sp)                                      # what one ping takes in along the track
    for p in range(max(pc - int(14 / sp), 0), min(pc + int(14 / sp) + 1, img.shape[0])):
        inside = np.abs(a - (p - pc) * sp) <= w / 2
        if not inside.any():
            continue
        ef = echo[inside].sum(0) * DA / w
        sf = shadow[inside].sum(0) * DA / w
        ef = np.clip(ef, 0, 1)
        sf = np.clip(sf, 0, 1 - ef)
        spk = np.exp(rng.normal(0.0, SPECKLE, len(cols)))
        r = ref[np.clip(cols, 0, len(ref) - 1)]
        row = img[p, np.clip(cols, 0, img.shape[1] - 1)]
        new = row * (1 - ef - sf) + K * r * spk * ef + np.minimum(row, NOISE * r) * sf
        img[p, cols[ok]] = new[ok]


def scores(img, sp):
    """Does a 12 m square hold more echo than the ground around it, and is the ground just beyond it darker?

    The echo is taken against the strip's own floor at each range, capped at 30 times it, and each ping is
    replaced by the weaker of itself and the next (a spike in one ping is interference).  E is its mean over
    a 12 m square; S is the mean shortfall below the floor over the 12 m by 16 m just beyond.  Each is set
    against its mean and spread over the 200 m around, so a field of boulders, where every square is bright
    and dark, scores little.  Returns the sum of the two, and the echo alone."""
    rel = np.clip(img / np.maximum(ndimage.uniform_filter1d(np.median(img, axis=0), 41), 1e-9), 0, 30.0)
    two = rel.copy()
    two[:-1] = np.minimum(rel[:-1], rel[1:])
    n, m = max(int(round(12.0 / sp)), 3), max(int(round(200.0 / sp)), 9)
    E = ndimage.uniform_filter(two, (n, int(12.0 / STEP)))
    S = ndimage.uniform_filter(1.0 - np.minimum(rel, 1.0), (n, int(16.0 / STEP)))
    shift = int(14.0 / STEP)
    S = np.concatenate([S[:, shift:], np.repeat(S[:, -1:], shift, axis=1)], axis=1)
    z = []
    for q, floor in ((E, 0.05), (S, 0.03)):
        mu = ndimage.uniform_filter(q, (m, int(200.0 / STEP)))
        var = np.clip(ndimage.uniform_filter(q * q, (m, int(200.0 / STEP))) - mu * mu, 0, None)
        z.append((q - mu) / np.sqrt(var + floor ** 2))
    return z[0] + np.clip(z[1], 0, None), z[0]


def peaks(sc, sp):
    """Values of the local maxima of a score map, one per 30 m."""
    m = ndimage.maximum_filter(sc, (max(int(30.0 / sp), 3), int(30.0 / STEP)))
    return sc[(sc == m) & (sc > 0)]


def load():
    """Strips by kind of ground, in order of roughness, and each dive's sediment floor by range."""
    names = ["smooth"] + ["%g to %g" % m for m in MID] + ["rough"]
    data = {k: [] for k in names}
    for f in sorted(glob.glob(os.path.join(C, "*.npz")) + glob.glob(os.path.join(P, "*.npz"))):
        z = np.load(f)
        kind, dive = os.path.basename(f).split("_")[:2]
        kind = kind.replace("to", " to ") if "to" in kind else kind
        for c in (0, 1):
            if "img%d" % c in z.files:
                data[kind].append(dict(img=z["img%d" % c].astype(np.float64), sp=float(z["sp%d" % c]), alt=float(z["alt%d" % c]), rough=float(z["roughness"]),
                                       name=os.path.basename(f)[:-4] + ("_port" if c == 0 else "_stbd"), key=(dive, c)))
    ref = {d["key"]: ndimage.uniform_filter1d(np.median(d["img"], axis=0), 41) for d in data["smooth"]}
    return {k: [d for d in v if d["key"] in ref] for k, v in data.items() if v}, ref


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    data, ref = load()
    rng = np.random.default_rng(1937)
    res = dict(planted_per_strip=PER_STRIP, noise=NOISE, speckle=SPECKLE, false_alarm_rates_per_sq_km=list(RATES))
    curves, shown, as64 = {}, {}, {}
    for kind, v in data.items():
        area = sum(d["img"].shape[0] * d["sp"] * (GMAX - GMIN) / 1e6 for d in v)
        native = {"bright and shadow": [], "bright alone": []}   # "bright and shadow" is the sum of the two scores
        for d in v:
            bs, b = scores(d["img"], d["sp"])
            native["bright and shadow"].append(peaks(bs, d["sp"]))
            native["bright alone"].append(peaks(b, d["sp"]))
        native = {k: np.sort(np.concatenate(x))[::-1] for k, x in native.items()}
        res[kind] = dict(strips=len(v), sq_km=round(area, 2), mean_roughness=round(float(np.mean([d["rough"] for d in v])), 1))
        for whole in (True, False):
            for K in KS:
                got = {"bright and shadow": [], "bright alone": []}
                for d in v:
                    img = d["img"].copy()
                    r = ref[d["key"]]
                    spots = []
                    for _ in range(PER_STRIP * 4):
                        pc, gc = int(rng.integers(12, img.shape[0] - 12)), int(rng.integers(40, img.shape[1] - 120))
                        if all(abs(pc - q[0]) * d["sp"] > 45 or abs(gc - q[1]) * STEP > 80 for q in spots):
                            spots.append((pc, gc))
                        if len(spots) == PER_STRIP:
                            break
                    for pc, gc in spots:
                        plant(img, r, d["sp"], d["alt"], pc, gc, rng.uniform(0, 2 * np.pi), K, rng, whole)
                    bs, b = scores(img, d["sp"])
                    hp, hg = max(int(8.0 / d["sp"]), 2), int(12.0 / STEP)
                    if kind == "smooth":      # the planted aircraft in the unit of waitt_contacts.py: strongest 5 m by 4 m mean, times the floor
                        sm = ndimage.uniform_filter(img / np.maximum(ndimage.uniform_filter1d(np.median(img, axis=0), 41), 1e-9),
                                                    (max(int(round(5.0 / d["sp"])), 1), int(4.0 / STEP)))
                        as64.setdefault((whole, K), []).extend(float(sm[max(pc - hp, 0):pc + hp + 1, max(gc - hg, 0):gc + hg + 1].max()) for pc, gc in spots)
                    for pc, gc in spots:
                        sl = (slice(max(pc - hp, 0), pc + hp + 1), slice(max(gc - hg, 0), gc + hg + 1))
                        got["bright and shadow"].append(bs[sl].max())
                        got["bright alone"].append(b[sl].max())
                    if whole and K == 10.0 and kind not in shown and len(spots) > 4:
                        shown[kind] = (img / r, d, spots)
                for det, g in got.items():
                    g = np.array(g)
                    row = dict(planted=len(g))
                    for rate in RATES:
                        k = int(rate * area)
                        thr = native[det][min(k, len(native[det]) - 1)]
                        row["found at %g false alarms per sq km" % rate] = round(float((g > thr).mean()), 3)
                    row["found with no false alarm in the sample (under 1 per %.0f sq km)" % area] = round(float((g > native[det][0]).mean()), 3)
                    res[kind]["%s, %g times the sediment floor, %s" % ("whole" if whole else "centre section", K, det)] = row
                    if det == "bright and shadow":
                        fa = (np.arange(len(native[det])) + 1) / area
                        pd = np.array([(g > t).mean() for t in native[det][:4000]])
                        curves[(kind, whole, K)] = (fa[:4000], pd)
        print(kind, json.dumps(res[kind])[:1500], flush=True)
    res["planted_aircraft_in_the_unit_of_section_64"] = {
        "%s, %g times the sediment floor" % ("whole" if w else "centre section", K): dict(
            median=round(float(np.median(v)), 1), p10=round(float(np.percentile(v, 10)), 1), p90=round(float(np.percentile(v, 90)), 1)) for (w, K), v in as64.items()}
    print(json.dumps(res["planted_aircraft_in_the_unit_of_section_64"]))
    json.dump(res, open(os.path.join(O, "waitt_plant.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 3, figsize=(19, 6.2), gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
    kinds = [k for k in data]
    xs = [res[k]["mean_roughness"] for k in kinds]
    cols = dict(zip(KS, ("tab:gray", "tab:green", "tab:blue", "tab:purple")))
    for whole in (True, False):
        for K in KS:
            key = "%s, %g times the sediment floor, bright and shadow" % ("whole" if whole else "centre section", K)
            ax[0].plot(xs, [res[k][key]["found at 1 false alarms per sq km"] for k in kinds], "o-" if whole else "s:", color=cols[K],
                       label="%s, echo %g times the sediment floor" % ("whole aircraft" if whole else "centre section only", K))
    ax[0].set_xlabel("roughness of the ground (scale of waitt_hide.py; under 8 is flat sediment, over 25 is rock)")
    ax[0].set_ylabel("share of planted aircraft found, at one false alarm per sq km")
    ax[0].set_ylim(0, 1.02)
    ax[0].legend(fontsize=7.5, loc="lower left")
    ax[0].set_title("planted Lockheed 10E in the raw records, by kind of ground", fontsize=10)
    for j, kind in enumerate(("smooth", "rough")):
        if kind in shown:
            rel, d, spots = shown[kind]
            ax[j + 1].imshow(rel, cmap="gray_r", vmin=0.3, vmax=6.0, aspect="auto", extent=[GMIN, GMAX, rel.shape[0] * d["sp"], 0], interpolation="nearest")
            for pc, gc in spots:
                ax[j + 1].plot(GMIN + gc * STEP, pc * d["sp"], "o", mfc="none", mec="tab:orange", ms=16, mew=0.8)
            ax[j + 1].set_title("%s ground with %d planted (circled), each 10 times the sediment floor\n%s" % (kind, len(spots), d["name"]), fontsize=9)
            ax[j + 1].set_xlabel("ground range, m")
            ax[j + 1].set_ylabel("m along the track")
    fig.suptitle("Synthetic aircraft planted in raw side-scan records of the Waitt 2009 survey. Data: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_plant.png"), dpi=100)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "fetch":
        fetch()
    else:
        main()
