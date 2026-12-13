#!/usr/bin/env python3
"""How high was the Navy aircraft when the one known photograph of Gardner was taken on 9 July 1937? (A null.)

The photograph (TIGHAR Research Document 2) shows a narrow wooded rim with surf in front, the lagoon behind it
and spits on the far side. 33 points were read off its shorelines by eye (PTS below). For a trial camera
(position, height, heading, tilt, roll, focal length) today's shoreline, from the Sentinel-2 near-infrared
median (data/s2_atoll.npz, made by atoll_fetch.py), is projected into the picture, and the cost is the mean
distance in picture rows from each traced point to the nearest projected shoreline. The height is fixed at
nine values in turn and everything else is fitted, three random starts each.
The photograph is fetched from tighar.org into data/photo1937/ (not kept in git).
Writes out/photo_1937.json and out/photo_1937.png"""
import os, json
import requests
import numpy as np
from PIL import Image
from scipy.optimize import differential_evolution
from scipy.ndimage import binary_erosion
import pyproj

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
URL = "https://tighar.org/images/lambrecht.jpg"; P = os.path.join(D, "photo1937", "lambrecht.jpg")
U0, V0 = 202.0, 345.0                                                          # centre of the 404 x 690 frame
PTS = np.array([(0, 475), (60, 462), (125, 448), (175, 440), (225, 426), (262, 410), (300, 397), (337, 381), (360, 372), (372, 355),   # near rim, lagoon side
                (0, 492), (100, 472), (200, 452), (300, 425), (350, 410), (400, 390),                                                   # near rim, beach
                (143, 347), (45, 341), (95, 344), (107, 357), (60, 362), (60, 370), (5, 384),                                           # lower left spit
                (12, 327), (60, 331), (110, 337),                                                                                       # upper left spit
                (60, 322), (150, 322), (240, 322), (320, 323),                                                                          # far shore
                (275, 329), (320, 333), (362, 337)], float)                                                                             # spit on the right
HEIGHTS = (80, 150, 250, 400, 600, 900, 1300, 1800, 2400)

def photo():
    if not os.path.exists(P):
        os.makedirs(os.path.dirname(P), exist_ok=True); open(P, "wb").write(requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=60).content)
    return np.asarray(Image.open(P).convert("L")).astype(np.float32)

def island():
    z = np.load(os.path.join(D, "s2_atoll.npz")); nir = z["nir"]; sea = np.median(nir[:, 5:40, 5:60], axis=(1, 2)); ok = (sea < 500) & (sea > 0)
    return np.median(nir[ok][:120].astype(np.float32), 0) > 1800, z["origin"]

def project(p, X):
    """Map points (east m, north m, 0) -> picture column, row for camera p = (east, north, height, heading, tilt down, roll, focal length in pixels)."""
    cx, cy, h, yaw, pitch, roll, f = p; y, t, r = np.radians(yaw), np.radians(pitch), np.radians(roll)
    F = np.array([np.sin(y) * np.cos(t), np.cos(y) * np.cos(t), -np.sin(t)]); Rt = np.array([np.cos(y), -np.sin(y), 0.0]); Dn = np.cross(F, Rt); Rt, Dn = Rt * np.cos(r) + Dn * np.sin(r), -Rt * np.sin(r) + Dn * np.cos(r)
    q = X - np.array([cx, cy, h]); z = q @ F; ok = z > 50; return U0 + f * (q[ok] @ Rt) / z[ok], V0 + f * (q[ok] @ Dn) / z[ok]

def cost(p, X):
    u, v = project(p, X); k = (u > -60) & (u < 464) & (v > 250) & (v < 560); u, v = u[k], v[k]
    if len(u) < 50: return 1e3
    return float(np.mean(np.minimum(np.sqrt(((PTS[:, 0, None] - u[None]) ** 2 + (PTS[:, 1, None] - v[None]) ** 2).min(1)), 25.0)))

def main():
    a = photo(); mask, origin = island(); edge = mask & ~binary_erosion(mask); rr, cc = np.nonzero(edge); X = np.c_[cc * 10.0 + 5, -(rr * 10.0 + 5), np.zeros(len(rr))][::2]
    B = [(5500, 15000), (-9000, 500), (225, 305), (0, 30), (-8, 8), (300, 4000)]; tr = pyproj.Transformer.from_crs(32701, 4326, always_xy=True); rows = []; fits = {}
    for h in HEIGHTS:
        b = min((differential_evolution(lambda q: cost((q[0], q[1], h, q[2], q[3], q[4], q[5]), X), B, seed=s, popsize=30, maxiter=300, tol=1e-8, polish=True) for s in range(3)), key=lambda r: r.fun)
        x = b.x; lon, lat = tr.transform(origin[0] + x[0], origin[1] + x[1]); fits[h] = (x[0], x[1], h, x[2], x[3], x[4], x[5])
        rows.append(dict(height_m=h, height_ft=round(h / 0.3048), mean_miss_rows=round(float(b.fun), 2), lat=round(lat, 4), lon=round(lon, 4), heading=round(float(x[2])), tilt_down=round(float(x[3]), 1), focal_px=round(float(x[5])))); print(rows[-1], flush=True)
    best = min(rows, key=lambda r: r["mean_miss_rows"]); out = dict(points_traced=len(PTS), by_height=rows, best=best, heights_within_half_a_row_of_best_ft=[r["height_ft"] for r in rows if r["mean_miss_rows"] < best["mean_miss_rows"] + 0.5], heights_within_one_row_of_best_ft=[r["height_ft"] for r in rows if r["mean_miss_rows"] < best["mean_miss_rows"] + 1.0])
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "photo_1937.json"), "w"), indent=1)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for k, h in enumerate((HEIGHTS[0], best["height_m"], HEIGHTS[-1])):
        u, v = project(fits[h], X); ax[k].imshow(a[290:540], cmap="gray", extent=(0, 404, 540, 290)); ax[k].plot(u, v, "r.", ms=1); ax[k].plot(PTS[:, 0], PTS[:, 1], "c+", ms=5); ax[k].set_xlim(0, 404); ax[k].set_ylim(540, 290)
        ax[k].set_title(f"camera at {round(h / 0.3048)} ft: mean miss {[r for r in rows if r['height_m'] == h][0]['mean_miss_rows']} rows", fontsize=9); ax[k].set_xticks([]); ax[k].set_yticks([])
    fig.suptitle("9 July 1937 photograph (grey), traced points (blue), today's shoreline seen from the fitted camera (red)", fontsize=9); fig.tight_layout(); fig.savefig(os.path.join(O, "photo_1937.png"), dpi=110)

if __name__ == "__main__":
    main()
