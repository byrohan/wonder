"""Where inside the Waitt survey could an aircraft go unnoticed because of the ground itself?

waitt_scan.py finds compact strong returns with a shadow.  On smooth sediment a planted aircraft shape is
recovered four times in five.  On rock it is one dark patch with a shadow among hundreds.  This script
measures that: it plants aircraft-sized shapes (the plan form of a Lockheed 10E, 11.8 by 16.8 m, with a
shadow) into real tiles of every image, runs the same scan, and records for each whether it came back and
how rough the ground was there (the local spread of brightness, which the scan stores for every 128 m of
the survey).  The recovery by roughness is then applied to the whole survey.

It is a statement about this scan, not about the analysts of 2009, who looked at the raw records with
trained eyes.  It marks the ground where anything aircraft-sized has the most company.

    python3 waitt_hide.py plant [i/n]    # the planting (about 25 s a tile; i/n lets copies share it)
    python3 waitt_hide.py                # gathers, writes out/waitt_hide.json, .csv, .npz and .png
"""
import glob
import json
import os
import sys
import warnings

import numpy as np
from scipy import ndimage

import waitt_scan as ws

H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "data", "mgds")
P = os.path.join(D, "plant")
OUT = os.path.join(H, "out")
PER_IMAGE = 2            # tiles per image
N = 50                   # shapes per tile
DEPTHS = (80, 0)         # the planted return: this many grey levels (of 255) darker than the ground; 0 means near black
                         # (15 to 70), which is how the confirmed hard contacts look in these images
SD_BINS = (0, 8, 12, 16, 20, 25, 30, 40, 60, 500)


def plane(angle):
    m = np.zeros((41, 41), bool)
    c = 20
    m[c - 6:c + 6, c - 1:c + 1] = True          # fuselage, 12 m
    m[c - 3:c, c - 8:c + 9] = True              # wing, 17 m
    m[c + 4:c + 6, c - 3:c + 3] = True          # tailplane
    return ndimage.rotate(m.astype(float), angle, reshape=False, order=1) > 0.4


def plant(base, depth, spots, rng):
    a = base.astype(np.float32)
    for y, x in spots:
        m = plane(rng.uniform(0, 180))
        sub = a[y - 20:y + 21, x - 20:x + 21]
        if depth:
            sub[m] = np.clip(sub[m] - depth * rng.uniform(0.7, 1.0, m.sum()), 5, 255)
        else:
            sub[m] = np.minimum(sub[m], rng.uniform(15, 70, m.sum()))
        sh = np.roll(m, 8 * (1 if rng.random() < 0.5 else -1), axis=0)
        sh = ndimage.binary_dilation(sh, iterations=1) & ~m
        sub[sh] = np.clip(sub[sh] + rng.uniform(35, 60, sh.sum()), 0, 254) if depth else np.maximum(sub[sh], rng.uniform(225, 254, sh.sum()))
    return np.clip(a, 0, 255).astype(np.uint8)


def one_tile(path, rng):
    import rasterio
    from rasterio.windows import Window
    T, PAD = ws.TILE, ws.PAD
    with rasterio.open(path) as ds:
        W, Hh = ds.width, ds.height
        for _ in range(30):
            x = int(rng.integers(-PAD, max(W - T, 1)))
            y = int(rng.integers(-PAD, max(Hh - T, 1)))
            base = ds.read(1, window=Window(x - PAD, y - PAD, T + 2 * PAD, T + 2 * PAD), boundless=True, fill_value=255)
            if (base < 255).mean() > 0.4:
                break
        else:
            return None
    rows0, coarse = ws.scan_tile(base, 0, 0)
    if coarse is None:
        return None
    blank = ndimage.uniform_filter((base == 255).astype(np.float32), 61) > 0.02
    spots = []
    for _ in range(4000):
        if len(spots) == N:
            break
        yy, xx = (int(v) for v in rng.integers(PAD + 30, PAD + T - 30, 2))
        if blank[yy, xx] or any(np.hypot(yy - ty, xx - tx) < 350 for ty, tx in spots):
            continue
        if any(np.hypot(yy - r["row"], xx - r["col"]) < 60 for r in rows0):      # not on top of something the scan already flags
            continue
        spots.append((yy, xx))
    if len(spots) < 5:
        return None
    rec = np.zeros((len(DEPTHS), len(spots)), bool)
    for k, d in enumerate(DEPTHS):
        rows = [r for r in ws.scan_tile(plant(base, d, spots, rng), 0, 0)[0] if ws.solid(r)]
        rec[k] = [any(np.hypot(r["row"] - ty, r["col"] - tx) < 15 for r in rows) for ty, tx in spots]
    cy = [(yy - PAD) // ws.COARSE for yy, _ in spots]
    cx = [(xx - PAD) // ws.COARSE for _, xx in spots]
    return dict(x=x, y=y, spots=np.array(spots), rec=rec, ok=coarse[0][cy, cx], busy=coarse[1][cy, cx], sd=coarse[2][cy, cx],
                false=len([r for r in rows0 if ws.solid(r)]), data_share=float((base < 255).mean()))


def do_plant(part=""):
    os.makedirs(P, exist_ok=True)
    files = sorted(glob.glob(os.path.join(D, "tif", "*.tif")))
    i, n = (int(v) for v in part.split("/")) if part else (0, 1)
    for k, f in enumerate(files):
        if k % n != i:
            continue
        name = os.path.basename(f)[:-4]
        for t in range(PER_IMAGE):
            out = os.path.join(P, "%s_%d.npz" % (name, t))
            if os.path.exists(out):
                continue
            r = one_tile(f, np.random.default_rng(1937 + 1000 * k + t))
            if r is None:
                np.savez(out, none=1)
            else:
                np.savez_compressed(out, **r)
                print(name, t, "planted", r["rec"].shape[1], "recovered", r["rec"].mean(1).round(2), "median roughness %.0f" % np.median(r["sd"]), flush=True)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sd, busy, rec = [], [], []
    tiles = 0
    for f in sorted(glob.glob(os.path.join(P, "*.npz"))):
        z = np.load(f)
        if "rec" not in z.files:
            continue
        tiles += 1
        sd.append(z["sd"] / np.maximum(z["ok"], 0.05))          # the stored value is a mean over the cell with blanks as zero
        busy.append(z["busy"] / np.maximum(z["ok"], 0.05))
        rec.append(z["rec"])
    sd, busy, rec = np.concatenate(sd), np.concatenate(busy), np.concatenate(rec, axis=1)
    b = np.digitize(sd, SD_BINS) - 1
    table = []
    for k in range(len(SD_BINS) - 1):
        m = b == k
        if m.sum() < 20:
            table.append(None)
            continue
        table.append(dict(roughness="%d to %d" % (SD_BINS[k], SD_BINS[k + 1]), planted=int(m.sum()),
                          **{"recovered_at_%d" % d: round(float(rec[j][m].mean()), 3) for j, d in enumerate(DEPTHS)}))
    # the whole survey: every 128 m cell of every image, counted once where images overlap (the first image wins)
    seen = {}
    for f in sorted(glob.glob(os.path.join(D, "hide", "*.npz"))):
        z = np.load(f)
        c = z["cmap"]
        west, north = float(z["west"]), float(z["north"])
        iy, ix = np.nonzero(c[0] > 0.5)
        ge = np.round((west + (ix + 0.5) * ws.COARSE) / ws.COARSE).astype(int)
        gn = np.round((north - (iy + 0.5) * ws.COARSE) / ws.COARSE).astype(int)
        s = c[2][iy, ix] / c[0][iy, ix]
        for e, n, v in zip(ge, gn, s):
            seen.setdefault((e, n), v)
    keys = np.array(list(seen.keys()))
    vals = np.array(list(seen.values()))
    kb = np.clip(np.digitize(vals, SD_BINS) - 1, 0, len(SD_BINS) - 2)
    cell = (ws.COARSE / 1852.0) ** 2
    strong = np.array([t["recovered_at_%d" % DEPTHS[-1]] if t else np.nan for t in table])
    for k in range(len(table)):                                  # a bin with too few plantings takes its neighbour's value
        if np.isnan(strong[k]):
            strong[k] = strong[k - 1] if k else np.nanmax(strong)
    p = strong[kb]
    for k, t in enumerate(table):
        if t:
            t["survey_sq_nm"] = round(float((kb == k).sum() * cell), 1)
            t["share_of_survey"] = round(float((kb == k).mean()), 4)
    res = dict(tiles=tiles, planted=int(rec.shape[1]), depths=list(DEPTHS),
               recovered_overall={str(d): round(float(rec[j].mean()), 3) for j, d in enumerate(DEPTHS)},
               by_roughness=[t for t in table if t],
               survey_cells_sq_nm=round(float(len(vals) * cell), 1),
               expected_recovery_over_survey=round(float(p.mean()), 3),
               sq_nm_where_recovery_under_half=round(float((p < 0.5).sum() * cell), 1),
               share_where_recovery_under_half=round(float((p < 0.5).mean()), 4),
               sq_nm_where_recovery_under_quarter=round(float((p < 0.25).sum() * cell), 1))
    # is the rough ground relief?  The slope of ETOPO 2022 (a 15 arc-second grid, mostly predicted from gravity) under each cell
    try:
        import seabed_where
        from pyproj import Transformer
        from scipy.interpolate import RegularGridInterpolator
        lat, lon, zz = seabed_where.grid()
        gy, gx = np.gradient(zz, (lat[1] - lat[0]) * 111195.0, (lon[1] - lon[0]) * 111195.0)
        fs = RegularGridInterpolator((lat, lon), np.degrees(np.arctan(np.hypot(gx, gy))), bounds_error=False)
        lo, la = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True).transform(keys[:, 0] * ws.COARSE, keys[:, 1] * ws.COARSE)
        lo = np.where((lon.min() > 0) & (lo < 0), lo + 360.0, lo)
        sl = fs(np.column_stack([la, lo]))
        res["relief_check"] = {"roughness %d to %d" % (a, b): dict(median_slope_deg=round(float(np.nanmedian(sl[(vals >= a) & (vals < b)])), 2),
                                                                    share_steeper_than_3_deg=round(float(np.nanmean(sl[(vals >= a) & (vals < b)] > 3)), 3))
                               for a, b in ((0, 8), (8, 20), (20, 30), (30, 500))}
    except Exception as err:                                     # the bathymetry is a side check; the rest stands without it
        res["relief_check"] = "not run: %r" % (err,)
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "waitt_hide.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(OUT, "waitt_hide.npz"), east_m=(keys[:, 0] * ws.COARSE).astype(np.int32),
                        north_m=(keys[:, 1] * ws.COARSE).astype(np.int32), roughness=vals.astype(np.float32), recovery=p.astype(np.float32))
    with open(os.path.join(OUT, "waitt_hide.csv"), "w") as fh:
        fh.write("roughness,planted,%s,survey_sq_nm,share_of_survey\n" % ",".join("recovered_at_%d" % d for d in DEPTHS))
        for t in res["by_roughness"]:
            fh.write("%s,%d,%s,%s,%s\n" % (t["roughness"], t["planted"], ",".join(str(t["recovered_at_%d" % d]) for d in DEPTHS),
                                             t["survey_sq_nm"], t["share_of_survey"]))
    fig, ax = plt.subplots(1, 2, figsize=(15, 8), gridspec_kw=dict(width_ratios=[1.5, 1]))
    sc = ax[0].scatter(keys[:, 0] * ws.COARSE / 1e3, keys[:, 1] * ws.COARSE / 1e3, c=p, s=0.4, marker="s", cmap="RdYlGn", vmin=0, vmax=1, linewidths=0)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("UTM zone 1N east, km")
    ax[0].set_ylabel("north, km")
    ax[0].set_title("share of planted aircraft shapes the scan gets back, by how rough the ground is\n"
                    "red: rock or relief, where an aircraft-sized return has company")
    plt.colorbar(sc, ax=ax[0], shrink=0.7)
    mid = [(SD_BINS[k] + min(SD_BINS[k + 1], 80)) / 2 for k in range(len(table)) if table[k]]
    for j, d in enumerate(DEPTHS):
        ax[1].plot(mid, [t["recovered_at_%d" % d] for t in table if t], "o-", label="planted %d grey levels darker than the ground" % d if d else "planted near black with a white shadow")
    ax[1].set_xlabel("roughness: spread of brightness within 60 m (grey levels)")
    ax[1].set_ylabel("share recovered")
    ax[1].set_ylim(0, 1)
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)
    fig.suptitle("Derived from Waitt, Rissolo and Dessner, MGDS (doi:10.1594/IEDA/314108), CC BY-NC-SA 3.0 US", fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "waitt_hide.png"), dpi=110)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "plant":
        do_plant(sys.argv[2] if len(sys.argv) > 2 else "")
    else:
        main()
