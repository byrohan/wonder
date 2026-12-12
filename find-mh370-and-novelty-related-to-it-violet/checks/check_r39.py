"""Independent re-run of log result R39 (Olive, A7), written from its description only.

Claim: a 34.77 km x 500 m rectangle between (92.40173 E, 34.97342 S) and
(92.68169 E, 34.76112 S) is 3415.6 m from the nearest traced 2018 Site 1 shading,
2395.1 m from the nearest of the 40 old gap polygons, and 5267 / 11547 / 95920 m
from three ship-track polylines.

Method here (differs from the original's UTM + shapely): WGS84 geodesics from
geographiclib, a local azimuthal-equidistant plane centred on the rectangle, and
explicit segment-to-segment distances in numpy. The original works in UTM zone
46S grid metres (scale 0.9996 near 93 E), so true distances should come out about
0.03-0.04 % longer than the claim.

    python checks/check_r39.py     # fetches three small GeoJSON files, prints and writes results/check_r39.json
"""
import json
import pathlib
import ssl
import urllib.request

import numpy as np
from geographiclib.geodesic import Geodesic

G = Geodesic.WGS84
HERE = pathlib.Path(__file__).resolve().parent.parent
DATA = HERE / "data" / "checks"
PIN = "https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/"
FILES = ["oi-2018-coverage-traced.geojson", "atsb-2014-2017-gaps.geojson", "caption-tracks.geojson"]
A = (-34.97342, 92.40173)
B = (-34.76112, 92.68169)
MID = G.InverseLine(A[0], A[1], B[0], B[1])
C0 = MID.Position(MID.s13 / 2)
LAT0, LON0 = C0["lat2"], C0["lon2"]


def fetch(name):
    DATA.mkdir(parents=True, exist_ok=True)
    out = DATA / name
    if not out.exists():
        try:
            import certifi
            ctx = ssl.create_default_context(cafile=certifi.where())
        except ImportError:
            ctx = ssl.create_default_context()
        req = urllib.request.Request(PIN + name, headers={"User-Agent": "wonder-mh370-check/1.0"})
        out.write_bytes(urllib.request.urlopen(req, timeout=60, context=ctx).read())
    return json.loads(out.read_text())


def proj(lon, lat):
    g = G.Inverse(LAT0, LON0, lat, lon)
    a = np.radians(g["azi1"])
    return g["s12"] * np.sin(a), g["s12"] * np.cos(a)


def rectangle():
    """Corners 250 m either side of the geodesic A-B, flat ends."""
    pts = []
    for (la, lo), azi in ((A, MID.azi1), (B, G.Inverse(B[0], B[1], A[0], A[1])["azi1"] + 180)):
        for side in (-90, 90):
            d = G.Direct(la, lo, azi + side, 250.0)
            pts.append(proj(d["lon2"], d["lat2"]))
    p = np.array([pts[0], pts[1], pts[3], pts[2]])
    return p


def seg_point(p, a, b):
    """Distances from points p (n,2) to segments a->b (m,2): (n,m)."""
    ab = b - a
    t = np.clip(((p[:, None, :] - a[None]) * ab[None]).sum(-1) / np.maximum((ab * ab).sum(-1), 1e-12)[None], 0, 1)
    c = a[None] + t[..., None] * ab[None]
    return np.linalg.norm(p[:, None, :] - c, axis=-1)


def crosses(a1, a2, b1, b2):
    def orient(p, q, r):
        return (q[..., 0] - p[..., 0]) * (r[..., 1] - p[..., 1]) - (q[..., 1] - p[..., 1]) * (r[..., 0] - p[..., 0])
    d1, d2 = orient(b1, b2, a1), orient(b1, b2, a2)
    d3, d4 = orient(a1, a2, b1), orient(a1, a2, b2)
    return bool(np.any((d1 * d2 < 0) & (d3 * d4 < 0)))


def inside(pt, ring):
    x, y = pt
    x1, y1 = ring[:-1, 0], ring[:-1, 1]
    x2, y2 = ring[1:, 0], ring[1:, 1]
    c = ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-30) + x1)
    return bool(c.sum() % 2)


def lines_of(geom):
    """Yield (ring_xy, is_polygon_exterior) for any GeoJSON geometry."""
    t, c = geom["type"], geom["coordinates"]
    if t == "LineString":
        yield c, None
    elif t == "MultiLineString":
        for l in c:
            yield l, None
    elif t == "Polygon":
        for i, r in enumerate(c):
            yield r, i == 0
    elif t == "MultiPolygon":
        for poly in c:
            for i, r in enumerate(poly):
                yield r, i == 0
    elif t == "GeometryCollection":
        for g in geom["geometries"]:
            yield from lines_of(g)


def distance(rect, geom):
    ra, rb = rect, np.roll(rect, -1, axis=0)
    best = np.inf
    centre = rect.mean(0)
    in_ext = in_hole = 0
    for ring, ext in lines_of(geom):
        xy = np.array([proj(p[0], p[1]) for p in ring])
        if len(xy) < 2:
            continue
        a, b = xy[:-1], xy[1:]
        for i in range(4):
            if crosses(ra[i], rb[i], a, b):
                return 0.0
        best = min(best, seg_point(rect, a, b).min(), seg_point(xy, ra, rb).min())
        if ext is not None and inside(centre, xy):
            if ext:
                in_ext += 1
            else:
                in_hole += 1
    if in_ext > in_hole:
        return 0.0
    return float(best)


def main():
    rect = rectangle()
    length = np.linalg.norm(rect[0] - rect[3])
    width = np.linalg.norm(rect[0] - rect[1])
    out = {"rectangle": dict(length_m=round(float(MID.s13), 1), width_m=round(float(width), 1),
                             area_km2=round(float(MID.s13 * 500 / 1e6), 4),
                             claim_area_km2_utm=17.38576)}
    claims = {FILES[0]: 3415.6, FILES[1]: 2395.1}
    for name in FILES:
        fc = fetch(name)
        rows = []
        for f in fc["features"]:
            pr = f.get("properties") or {}
            label = pr.get("site") or " ".join(str(pr[k]) for k in ("ship", "from_utc") if k in pr) or name
            rows.append((distance(rect, f["geometry"]), str(label)))
        rows.sort()
        out[name] = dict(n_features=len(rows), nearest=[dict(label=l, metres=round(d, 1)) for d, l in rows[:4]],
                         all=[dict(label=l, metres=round(d, 1)) for d, l in rows] if len(rows) <= 12 else None,
                         claim_nearest_m=claims.get(name))
    (HERE / "results" / "check_r39.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
