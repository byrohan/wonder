"""Where would a lasting contrail from the southern routes be when the next satellite looked, and is it there?

Takes the contrail pieces predicted by contrail_routes.py (routes ending 36-40 S flown near FL340-350), carries
both ends of each piece with the ERA5 wind at that level to the time of the Terra daytime pass (about 04:40 UTC
on 8 March 2014), and draws them on the Terra 11-micron image (NASA GIBS).  Output: figs/contrail_south.png,
results/contrail_south.json
"""
import json
import sys
from pathlib import Path

import numpy as np

import contrail_routes as CR
import imagery
import paths
import sat

HERE = Path(__file__).resolve().parent
LAYER, DATE = "MODIS_Terra_Brightness_Temp_Band31_Day", "2014-03-08"
T_IMG = 86400 + 4 * 3600 + 40 * 60          # 04:40 UTC on 8 March, in seconds after 7 March 00:00


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy import ndimage
    rts = json.loads((HERE / "results" / "contrail_routes.json").read_text())
    atm = paths.Atmos()
    cubes = {}
    box = [-44.0, -32.0, 84.0, 108.0]
    img, _ = imagery.load(LAYER, DATE, *box, res=0.01)
    out = []
    fig, ax = plt.subplots(1, 2, figsize=(18, 8))
    fill = np.where(np.isfinite(img), img, np.nanmedian(img))
    hp = fill - ndimage.median_filter(fill, size=25)
    ax[0].imshow(img, extent=[box[2], box[3], box[0], box[1]], cmap="gray_r", vmin=225, vmax=292, interpolation="nearest")
    ax[1].imshow(hp, extent=[box[2], box[3], box[0], box[1]], cmap="gray_r", vmin=-4, vmax=2, interpolation="nearest")
    al = np.arange(-44, -32, 0.1)
    ao = paths.arc_lon_v(sat.hms("00:19:29.416"), 18400.0, al, 0.0)
    for a in ax:
        a.plot(ao, al, "c-", lw=1, label="7th arc")
    for r in rts:
        for fl, lv in r["levels"].items():
            fl = int(fl)
            for p in lv["pieces"]:
                if fl not in cubes:
                    cubes[fl] = atm.cube(fl)
                t0, t1 = p["t0"], p["t1"]
                # times in contrail_routes are on the paths.T clock; convert to seconds after 7 March 00:00 as paths.sample expects
                a0 = CR.advect(None, cubes, fl, t0, p["lat0"], p["lon0"], T_IMG if T_IMG > t0 else t0 + 4.4 * 3600)
                a1 = CR.advect(None, cubes, fl, t1, p["lat1"], p["lon1"], T_IMG if T_IMG > t1 else t1 + 4.4 * 3600)
                km = float(np.hypot((p["lat1"] - p["lat0"]) * 111.2, (p["lon1"] - p["lon0"]) * 111.2 * np.cos(np.radians(p["lat0"]))))
                if km < 5:
                    continue
                # image temperature along the advected line, against the surroundings
                n = 40
                la = np.linspace(a0[0], a1[0], n); lo = np.linspace(a0[1], a1[1], n)
                ii = np.clip(((box[1] - la) / 0.01).astype(int), 0, img.shape[0] - 1)
                jj = np.clip(((lo - box[2]) / 0.01).astype(int), 0, img.shape[1] - 1)
                inside = (la > box[0]) & (la < box[1]) & (lo > box[2]) & (lo < box[3])
                rec = {"end_lat": r["end_lat"], "fl": fl, "km": km, "rhi_max": p["rhi_max"], "formed": [p["lat0"], p["lon0"], p["lat1"], p["lon1"]],
                       "at_image_time": [a0[0], a0[1], a1[0], a1[1]], "inside_image": bool(inside.all()),
                       "bt_along_line_median": float(np.nanmedian(img[ii, jj])) if inside.any() else None,
                       "highpass_along_line_median": float(np.nanmedian(hp[ii, jj])) if inside.any() else None,
                       "highpass_min": float(np.nanmin(hp[ii, jj])) if inside.any() else None}
                out.append(rec)
                for a in ax:
                    a.plot([p["lon0"], p["lon1"]], [p["lat0"], p["lat1"]], "y-", lw=1.5)
                    a.plot([a0[1], a1[1]], [a0[0], a1[0]], "r-", lw=1.5)
                print(f"route ending {r['end_lat']:.1f} at FL{fl}: {km:.0f} km piece formed {p['lat0']:.1f},{p['lon0']:.1f} -> {p['lat1']:.1f},{p['lon1']:.1f} (RHi max {100 * p['rhi_max']:.0f} %); "
                      f"at 04:40 UTC it would lie {a0[0]:.1f},{a0[1]:.1f} -> {a1[0]:.1f},{a1[1]:.1f}; scene temperature there {rec['bt_along_line_median']} K, "
                      f"line-minus-surroundings {rec['highpass_along_line_median']} K")
    ax[0].set_title("Terra 11 um brightness temperature, 8 March 2014 (pass about 04:40 UTC); yellow = where a contrail would form, red = where the wind carries it by the pass", fontsize=8)
    ax[1].set_title("same, local background removed (25 px median); dark = colder than surroundings", fontsize=8)
    for a in ax:
        a.set_xlabel("lon E"); a.set_ylabel("lat"); a.grid(alpha=0.2)
    fig.tight_layout(); fig.savefig(HERE / "figs" / "contrail_south.png", dpi=80)
    cold = float((img < 240).mean()); mid = float(((img >= 240) & (img < 270)).mean())
    print(f"scene: {100 * cold:.0f} % colder than 240 K (thick high cloud), {100 * mid:.0f} % 240-270 K (cloud), {100 * (1 - cold - mid):.0f} % warmer (low cloud or sea)")
    (HERE / "results" / "contrail_south.json").write_text(json.dumps({"pieces": out, "scene_fraction_below_240K": cold, "scene_fraction_240_270K": mid}, indent=1))


if __name__ == "__main__":
    main()
