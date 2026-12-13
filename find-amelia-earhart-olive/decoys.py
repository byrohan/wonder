#!/usr/bin/env python3
"""How many island-sized cloud shadows lie on the sea around Howland on an ordinary morning?

Howland is 1.8 square km of sand a few metres high. From the air a small cumulus cloud's shadow on the sea is
a dark patch of the same kind, and every searcher's account of this region mentions them. Sentinel-2 has
photographed the 110 km square that holds Howland and Baker (tile 1NEA) about 300 times since 2015, at 2215 GMT
(1045 by Howland's clock). Each pass is read at 80 m; clouds are pixels more than 0.15 brighter in near
infrared than the local sea (a background more than 0.08 above the darkest sea in the pass counts as cloud;
a pass with no dark sea at all counts as overcast); connected clouds are sized. Each cloud throws one shadow of about its own size.

Counted: clouds between half and twice Howland's area (0.9 to 3.6 square km) per 1,000 square km, and the
number expected within 10 and 20 nm of an aircraft. Writes data/decoys.npz (cache) and out/decoys.json"""
import os, json, time
import numpy as np, rasterio
from concurrent.futures import ThreadPoolExecutor
from rasterio.warp import transform
from scipy import ndimage
from pystac_client import Client

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
ISLANDS = {"Howland": (0.807, -176.617), "Baker": (0.194, -176.477)}; N = 1372; PX = 0.08 ** 2 * (10980 / 8 / N) ** 2   # square km per pixel
LO, HI = 0.9, 3.6

def one(item):
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2"):
            with rasterio.open(item.assets["nir"].href) as ds:
                a = ds.read(1, out_shape=(N, N)).astype(np.float32); f = ds.width / N; xs, ys = transform("EPSG:4326", ds.crs, [v[1] for v in ISLANDS.values()], [v[0] for v in ISLANDS.values()]); rc = [tuple(np.array(ds.index(x, y)) / f) for x, y in zip(xs, ys)]
        valid = a > 0
        if valid.mean() < 0.2: return None
        b = a.copy(); b[~valid] = np.nan; k = 8; c = b[: N // k * k, : N // k * k].reshape(N // k, k, N // k, k); import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); bg = np.nanpercentile(c, 25, axis=(1, 3))
        bg = np.where(np.isfinite(bg), bg, np.nanmedian(bg)); bg = ndimage.median_filter(bg, size=15); bg = ndimage.zoom(bg, k, order=1); full = np.full((N, N), np.nanmedian(bg), np.float32); full[: bg.shape[0], : bg.shape[1]] = bg
        dark = float(np.nanpercentile(b, 2))                                   # the darkest sea in the pass
        if dark > 3000: return dict(id=item.id, when=item.datetime.strftime("%Y-%m-%d"), valid_km2=float(valid.sum() * PX), cloud_fraction=1.0, areas=np.zeros(0, np.float32))   # overcast: no clear sea anywhere
        full = np.minimum(full, dark + 800)                                    # a bright background is cloud, not sea
        cloud = valid & (a - full > 1500); lab, n = ndimage.label(cloud); areas = ndimage.sum(cloud, lab, np.arange(1, n + 1)) * PX; cen = ndimage.center_of_mass(cloud, lab, np.arange(1, n + 1)) if n else []
        keep = np.array([all((r - ir) ** 2 + (cc - ic) ** 2 > (4.0 / 0.08) ** 2 for ir, ic in rc) for r, cc in cen], bool) if n else np.zeros(0, bool)
        return dict(id=item.id, when=item.datetime.strftime("%Y-%m-%d"), valid_km2=float(valid.sum() * PX), cloud_fraction=float(cloud.sum() / valid.sum()), areas=areas[keep].astype(np.float32))
    except Exception as e:
        return str(e)[:100]

def main():
    os.makedirs(D, exist_ok=True); p = os.path.join(D, "decoys.npz")
    if not os.path.exists(p):
        items = list(Client.open("https://earth-search.aws.element84.com/v1").search(collections=["sentinel-2-l2a"], intersects={"type": "Point", "coordinates": [ISLANDS["Howland"][1], ISLANDS["Howland"][0]]}, max_items=1000).items()); t = time.time()
        with ThreadPoolExecutor(8) as ex: res = list(ex.map(one, items))
        good = [r for r in res if isinstance(r, dict)]; print(len(items), "passes,", len(good), "read,", round(time.time() - t), "s; failures:", [r for r in res if isinstance(r, str)][:3])
        np.savez_compressed(p, ids=np.array([r["id"] for r in good]), when=np.array([r["when"] for r in good]), valid=np.array([r["valid_km2"] for r in good]), cf=np.array([r["cloud_fraction"] for r in good]), n=np.array([len(r["areas"]) for r in good]), areas=np.concatenate([r["areas"] for r in good]))
    z = np.load(p); when = z["when"]; valid = z["valid"]; cf = z["cf"]; idx = np.r_[0, np.cumsum(z["n"])]; areas = [z["areas"][idx[i]: idx[i + 1]] for i in range(len(when))]; month = np.array([int(w[5:7]) for w in when])
    dens = np.array([((a >= LO) & (a <= HI)).sum() / v * 1000 for a, v in zip(areas, valid)]); dens_big = np.array([(a >= LO).sum() / v * 1000 for a, v in zip(areas, valid)]); small = np.array([((a >= 0.1) & (a < LO)).sum() / v * 1000 for a, v in zip(areas, valid)])
    def block(m, label):
        d = dens[m]; e = dict(passes=int(m.sum()), cloud_fraction_median=round(float(np.median(cf[m])), 3), island_sized_per_1000_km2_p10_p50_p90=[round(float(x), 1) for x in np.percentile(d, [10, 50, 90])], mean=round(float(d.mean()), 1), share_of_passes_with_none_in_the_tile=round(float((d == 0).mean()), 3))
        for r in (10, 20):
            ar = np.pi * (r * 1.852) ** 2 / 1000; e[f"expected_within_{r}_nm_p10_p50_p90"] = [round(float(x * ar), 1) for x in np.percentile(d, [10, 50, 90])]; e[f"share_of_passes_with_at_least_one_expected_within_{r}_nm"] = round(float((d * ar >= 1).mean()), 3); e[f"share_of_passes_with_five_or_more_within_{r}_nm"] = round(float((d * ar >= 5).mean()), 3)
        e["at_least_island_sized_per_1000_km2_median"] = round(float(np.median(dens_big[m])), 1); e["smaller_clouds_0p1_to_0p9_km2_per_1000_km2_median"] = round(float(np.median(small[m])), 1); print(label, e); return e
    out = dict(tile="1NEA", pass_time_gmt="2215", island_sized_km2=[LO, HI], pixel_km2=round(PX, 5), all_months=block(np.ones(len(when), bool), "all months"), june_to_august=block((month >= 6) & (month <= 8), "June-August"))
    m = (month >= 6) & (month <= 8)
    for lo, hi in ((0, 0.05), (0.05, 0.15), (0.15, 0.35), (0.35, 0.7), (0.7, 1.01)):
        mm = (cf >= lo) & (cf < hi)
        if mm.sum() >= 5: out[f"cloud_fraction_{lo}_to_{hi}"] = block(mm, f"cloud fraction {lo}-{hi}")
    out["by_month_median_per_1000_km2"] = {str(k): round(float(np.median(dens[month == k])), 1) for k in range(1, 13)}; print(out["by_month_median_per_1000_km2"])
    json.dump(out, open(os.path.join(O, "decoys.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
