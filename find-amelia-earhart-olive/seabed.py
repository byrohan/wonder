#!/usr/bin/env python3
"""The seabed below the Nikumaroro reef, from public ship sonar.

NOAA's National Centers for Environmental Information keep a mosaic of all archived multibeam sonar surveys
(3 arc-second grid, about 92 m). Four cruises crossed the island's flanks: Melville 1999, Okeanos Explorer
(two legs, 2017) and Falkor 2017. This script fetches the mosaic around the island and asks:

1. How much of the seabed within 1, 2 and 5 km of the reef edge is mapped at all, and how shallow does the
   mapping reach?
2. Below the reef strip north of the Norwich City wreck (where the landing account puts the aircraft), how
   steep is the slope, and where does it first ease enough for wreckage to come to rest?

The reef edge comes from the Sentinel-2 stack of atoll_fetch.py. Writes out/seabed.json, out/seabed.png"""
import os, json
import numpy as np, requests, rasterio
from scipy import ndimage
from scipy.spatial import cKDTree
from pyproj import Transformer
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
BB = (-174.66, -4.80, -174.38, -4.56); PX = 1 / 1200.0; WRECK = (-4.66083, -174.54444)
URL = "https://gis.ngdc.noaa.gov/arcgis/rest/services/multibeam_mosaic/ImageServer/exportImage"

def mosaic():
    p = os.path.join(D, "mb", "mosaic_native.tif"); os.makedirs(os.path.dirname(p), exist_ok=True)
    if not os.path.exists(p):
        w, h = round((BB[2] - BB[0]) / PX), round((BB[3] - BB[1]) / PX)
        r = requests.get(URL, params=dict(bbox=",".join(map(str, BB)), bboxSR=4326, imageSR=4326, size=f"{w},{h}", format="tiff", pixelType="F32", noData=-9999, interpolation="RSP_NearestNeighbor", f="image"), headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content)
    with rasterio.open(p) as ds:
        z = ds.read(1).astype(float); z[(z <= -9000) | (z >= 0)] = np.nan; return z, ds.transform

def reef_edge():
    """Outline of island plus reef flat, in UTM zone 1S metres, from the median near-infrared image."""
    s = np.load(os.path.join(D, "s2_atoll.npz")); nir = s["nir"][::3].astype(np.float32); x0, y0 = s["origin"]
    sea = np.median(nir[:, 350:700, 5:60], axis=(1, 2)); med = np.median(nir - sea[:, None, None], axis=0); m = med > 150
    lab, n = ndimage.label(m); big = lab == (1 + np.argmax(ndimage.sum(m, lab, range(1, n + 1)))); solid = ndimage.binary_fill_holes(big)
    return solid, x0, y0

def main():
    z, tr = mosaic(); solid, x0, y0 = reef_edge(); T = Transformer.from_crs(4326, 32701, always_xy=True)
    rr, cc = np.mgrid[0:z.shape[0], 0:z.shape[1]]; lon = tr.c + (cc + 0.5) * tr.a; lat = tr.f + (rr + 0.5) * tr.e; X, Y = T.transform(lon, lat)
    edge = solid & ~ndimage.binary_erosion(solid); er, ec = np.where(edge); ex = x0 + (ec + 0.5) * 10; ey = y0 - (er + 0.5) * 10; tree = cKDTree(np.c_[ex, ey]); dist, idx = tree.query(np.c_[X.ravel(), Y.ravel()]); dist = dist.reshape(z.shape)
    # inside the island/reef outline? (mosaic pixels whose centre falls on the Sentinel-2 mask)
    ci = np.floor((X - x0) / 10).astype(int); ri = np.floor((y0 - Y) / 10).astype(int); ok = (ri >= 0) & (ri < solid.shape[0]) & (ci >= 0) & (ci < solid.shape[1]); inside = np.zeros(z.shape, bool); inside[ok] = solid[ri[ok], ci[ok]]
    sea = ~inside; have = np.isfinite(z); out = dict(grid="3 arc-seconds (about 92 m)", surveys=["Melville 1999 (AVON02MV)", "Okeanos Explorer 2017 (EX1701, EX1703)", "Falkor 2017 (FK171005)"], coverage={}, shallowest_sounding_m=round(float(-np.nanmax(z))))
    for a, b in ((0, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 5000)):
        m = sea & (dist >= a) & (dist < b); out["coverage"][f"{a}-{b} m from reef edge"] = dict(cells=int(m.sum()), share_mapped=round(float(have[m].mean()), 2), median_depth_m=round(float(-np.nanmedian(z[m & have]))) if (m & have).any() else None)
    # the sector off the strip: seabed whose nearest reef-edge point lies 100-700 m north of the wreck on the west side
    wx, wy = T.transform(WRECK[1], WRECK[0]); near_e = ex[idx].reshape(z.shape); near_n = ey[idx].reshape(z.shape); sector = sea & (near_n > wy + 100) & (near_n <= wy + 700) & (near_e < wx + 200) & (X < near_e + 50)
    gy, gx = np.gradient(z); cell_e = 1 / 1200 * 111320 * np.cos(np.radians(4.66)); cell_n = 1 / 1200 * 110574
    slope = np.degrees(np.arctan(np.hypot(gx / cell_e, gy / cell_n))); prof = []
    for a in range(0, 4000, 250):
        m = sector & (dist >= a) & (dist < a + 250); k = m & have
        prof.append(dict(from_reef_edge_m=[a, a + 250], cells=int(m.sum()), mapped=int(k.sum()), depth_m=round(float(-np.nanmedian(z[k]))) if k.any() else None, slope_deg=round(float(np.nanmedian(slope[k])), 1) if np.isfinite(slope[k]).any() else None))
    out["off_the_strip"] = prof; k = sector & have
    out["off_the_strip_first_mapped"] = dict(distance_from_reef_edge_m=round(float(dist[k].min())), depth_m=round(float(-z[k][np.argmin(dist[k])])))
    first = float(dist[k].min()); d0 = float(-z[k][np.argmin(dist[k])]); out["mean_slope_reef_edge_to_first_sounding_deg"] = round(float(np.degrees(np.arctan(d0 / first))), 1)
    for lim in (20, 15, 10):
        e = k & np.isfinite(slope) & (slope < lim); out[f"nearest_seabed_gentler_than_{lim}_deg"] = dict(distance_from_reef_edge_m=round(float(dist[e].min())), depth_m=round(float(-z[e][np.argmin(dist[e])]))) if e.any() else None
    for dep in (200, 500, 1000, 1500, 2000, 3000):
        e = k & (-z >= dep); out[f"distance_to_{dep}_m_depth"] = round(float(dist[e].min())) if e.any() else None
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "seabed.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 2, figsize=(15, 6.5)); ext = (BB[0], BB[2], BB[1], BB[3])
    im = ax[0].imshow(-z, extent=ext, cmap="viridis_r", vmin=0, vmax=4000); ax[0].contour(lon, lat, inside.astype(float), [0.5], colors="k", linewidths=0.8); ax[0].contour(lon, lat, sector.astype(float), [0.5], colors="r", linewidths=0.8); ax[0].plot(WRECK[1], WRECK[0], "r*"); plt.colorbar(im, ax=ax[0], shrink=0.8, label="depth, m"); ax[0].set_title("archived multibeam soundings (white = none); red = sector off the reef strip", fontsize=9)
    im = ax[1].imshow(slope, extent=ext, cmap="magma", vmin=0, vmax=45); ax[1].contour(lon, lat, inside.astype(float), [0.5], colors="w", linewidths=0.8); plt.colorbar(im, ax=ax[1], shrink=0.8, label="slope, degrees"); ax[1].set_title("seabed slope", fontsize=9)
    plt.tight_layout(); plt.savefig(os.path.join(O, "seabed.png"), dpi=110)

if __name__ == "__main__":
    main()
