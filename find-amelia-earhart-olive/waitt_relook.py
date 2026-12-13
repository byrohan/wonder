"""The places inside the Waitt survey most worth a second look, as a list.

Three kinds of ground inside the surveyed outline were not searched as well as the rest:

  strips     seabed held only straight below the vehicle or at the edge of its range (waitt_lines.py);
  no track   seabed with mosaic data but no raw track in the archive's listing, so the geometry is unknown;
  rough      rock and relief, where the scan of waitt_hide.py gets back under a quarter of planted aircraft shapes.

Each connected patch gets the chance the pooled map of where_pooled.py gives it: the map before the sonar
searches, times the chance that a search of that kind would have missed an aircraft lying there.  The list is
ordered by chance per square mile, which is what a ship's day buys.

Reads out/waitt_lines_class.npz, out/where_pooled.npz and (if there) out/waitt_hide.npz.
Writes out/waitt_relook.csv, out/waitt_relook.json and out/waitt_relook.png.
"""
import csv
import json
import os

import numpy as np
from pyproj import Transformer
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator

import where
from where_pooled import PD_GOOD, PD_POOR, PD_UNKNOWN

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
PD_ROUGH = 0.4            # rock: the same guess as for a poor look
MIN_SQ_NM = 0.3


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    z = np.load(os.path.join(O, "waitt_lines_class.npz"))
    cls = z["cls"]
    X0, Y0, CELL = (float(v) for v in z["origin"])
    w = np.load(os.path.join(O, "where_pooled.npz"))
    xc = (w["x_edges_nm"][:-1] + w["x_edges_nm"][1:]) / 2
    yc = (w["y_edges_nm"][:-1] + w["y_edges_nm"][1:]) / 2
    cell_model = (xc[1] - xc[0]) * (yc[1] - yc[0])
    after_all = float((w["prior"] * (1 - w["found_share"])).sum())                 # what the searches leave, as a share of the map before them
    dens = RegularGridInterpolator((yc, xc), w["prior"] / cell_model, bounds_error=False, fill_value=0.0)   # per sq nm, before the searches
    tr = Transformer.from_crs("EPSG:32601", "EPSG:4326", always_xy=True)
    ny, nx = cls.shape
    E = X0 + (np.arange(nx) + 0.5) * CELL
    N = Y0 + (np.arange(ny) + 0.5) * CELL
    cell = (CELL / 1852.0) ** 2

    def model_xy(e, n):
        lon, lat = tr.transform(e, n)
        return ((np.asarray(lon) - where.HOWLAND[1]) * where.NM_PER_DEG * np.cos(np.radians(where.HOWLAND[0])),
                (np.asarray(lat) - where.HOWLAND[0]) * where.NM_PER_DEG, lat, lon)

    kinds = {"strip seen only under the vehicle or at the edge": (cls == 1, PD_POOR), "no track listed": (cls == 0, PD_UNKNOWN)}
    rough = None
    hp = os.path.join(O, "waitt_hide.npz")
    if os.path.exists(hp):
        h = np.load(hp)
        rough = np.zeros(cls.shape, bool)
        k = int(round(128 / CELL))
        bad = h["recovery"] < 0.25
        iy = np.round((h["north_m"][bad] - Y0) / CELL).astype(int)
        ix = np.round((h["east_m"][bad] - X0) / CELL).astype(int)
        for dy in range(-k // 2, k // 2 + 1):
            for dx in range(-k // 2, k // 2 + 1):
                yy, xx = iy + dy, ix + dx
                ok = (yy >= 0) & (yy < ny) & (xx >= 0) & (xx < nx)
                rough[yy[ok], xx[ok]] = True
        rough &= (cls >= 2) & (cls != 255)                                         # rough ground that was held at a good range
        kinds["rough ground (held at a good range)"] = (rough, PD_ROUGH)
    rows, totals = [], {}
    for kind, (mask, pd) in kinds.items():
        lab, n = ndimage.label(ndimage.binary_closing(mask, iterations=1) & (cls != 255), structure=np.ones((3, 3)))
        sl = ndimage.find_objects(lab)
        area = ndimage.sum(mask, lab, np.arange(1, n + 1)) * cell
        yy, xx = np.nonzero(mask & (cls != 255))                                    # the whole of this kind, small pieces included
        mx, my, _, _ = model_xy(E[xx], N[yy])
        tot_share = float(dens(np.column_stack([my, mx])).sum() * cell * (1 - pd)) / after_all
        tot_area = len(yy) * cell
        pieces = int((area >= 0.02).sum())
        for i in np.nonzero(area >= MIN_SQ_NM)[0]:
            ys, xs = sl[i]
            m = (lab[ys, xs] == i + 1) & mask[ys, xs]
            yy, xx = np.nonzero(m)
            e, nn = E[xs][xx], N[ys][yy]
            mx, my, lat, lon = model_xy(e, nn)
            share = float(dens(np.column_stack([my, mx])).sum() * cell * (1 - pd)) / after_all
            c = np.cov(np.vstack([e, nn])) if len(e) > 2 else np.eye(2)
            ev = np.sqrt(np.clip(np.linalg.eigvalsh(c), 1.0, None)) * 3.46          # full length of a uniform strip
            al, ac = where.to_line(mx.mean(), my.mean())
            rows.append(dict(kind=kind, lat=round(float(np.mean(lat)), 4), lon=round(float(np.mean(lon)), 4), utm_e=round(float(e.mean())),
                             utm_n=round(float(nn.mean())), along_line_nm=round(float(al), 1), across_line_nm=round(float(ac), 1), sq_nm=round(float(area[i]), 2),
                             length_km=round(float(ev[1]) / 1000, 1), width_km=round(float(ev[0]) / 1000, 2),
                             share_of_what_remains_pct=round(100 * share, 4), pct_per_100_sq_nm=round(100 * share / area[i] * 100, 2)))
        totals[kind] = dict(pieces_over_0p02_sq_nm=pieces, pieces_over_0p3_sq_nm=int((area >= MIN_SQ_NM).sum()), sq_nm=round(float(tot_area), 1), share_of_what_remains_pct=round(100 * tot_share, 2),
                            pct_per_100_sq_nm=round(100 * tot_share / max(tot_area, 1e-9) * 100, 2), assumed_chance_found=pd)
        print("%-50s %7.1f sq nm  %.2f%% of what remains  %.2f%% per 100 sq nm" % (kind, tot_area, 100 * tot_share, 100 * tot_share / max(tot_area, 1e-9) * 100))
    rows.sort(key=lambda r: -r["pct_per_100_sq_nm"])
    for k, r in enumerate(rows):
        r["rank"] = k + 1
    with open(os.path.join(O, "waitt_relook.csv"), "w", newline="") as f:
        wr_ = csv.DictWriter(f, fieldnames=["rank"] + [k for k in rows[0] if k != "rank"])
        wr_.writeheader()
        wr_.writerows(rows)
    big = sorted(rows, key=lambda r: -r["share_of_what_remains_pct"])[:10]
    res = dict(totals=totals, patches_listed=len(rows), min_sq_nm=MIN_SQ_NM,
               best_by_density=[{k: r[k] for k in ("kind", "lat", "lon", "sq_nm", "length_km", "width_km", "share_of_what_remains_pct", "pct_per_100_sq_nm")} for r in rows[:10]],
               largest_by_share=[{k: r[k] for k in ("kind", "lat", "lon", "sq_nm", "length_km", "width_km", "share_of_what_remains_pct", "pct_per_100_sq_nm")} for r in big])
    json.dump(res, open(os.path.join(O, "waitt_relook.json"), "w"), indent=1)
    for r in rows[:12]:
        print("  #%2d %-48s %.4fN %.4fW  %5.2f sq nm  %4.1f x %4.2f km  %.3f%%  (%.2f%% per 100 sq nm)" % (
            r["rank"], r["kind"], r["lat"], -r["lon"], r["sq_nm"], r["length_km"], r["width_km"], r["share_of_what_remains_pct"], r["pct_per_100_sq_nm"]))
    fig, ax = plt.subplots(figsize=(9, 13))
    show = np.full(cls.shape, np.nan)
    show[(cls != 255)] = 0
    show[cls == 1] = 1
    show[cls == 0] = 2
    if rough is not None:
        show[rough] = 3
    from matplotlib.colors import ListedColormap
    ax.imshow(show[::3, ::3], origin="lower", extent=[X0 / 1e3, (X0 + nx * CELL) / 1e3, Y0 / 1e3, (Y0 + ny * CELL) / 1e3], interpolation="nearest",
              cmap=ListedColormap(["#dfe6ee", "#e07b00", "#c0392b", "#6c3483"]), vmin=0, vmax=3)
    for r in rows[:15]:
        ax.plot(r["utm_e"] / 1e3, r["utm_n"] / 1e3, "o", mfc="none", mec="k", ms=9)
        ax.annotate(str(r["rank"]), (r["utm_e"] / 1e3, r["utm_n"] / 1e3), xytext=(5, 5), textcoords="offset points", fontsize=8)
    ax.set_xlabel("UTM zone 1N east, km")
    ax.set_ylabel("north, km")
    ax.set_title("Inside the Waitt survey: orange, seen only under the vehicle or at the edge; red, no track listed;\n"
                 "purple, rough ground. Circles: the 15 patches with the most chance per square mile.\n"
                 "Derived from Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_relook.png"), dpi=100)


if __name__ == "__main__":
    main()
