#!/usr/bin/env python3
"""Which side of Howland?  A 2-D dead-reckoning simulation from the Nukumanu position to the sun line.

The navigator steers for Howland from where he BELIEVES he is, allowing for the wind he BELIEVES in.
The aircraft actually moves through the 20CRv3 wind (ensemble mean + a per-draw error from the spread).
Believed and true positions separate until a fix resets belief to truth (+/- fix error).
We record (a) where the aircraft is relative to the two candidate ships at 1030 GMT, and
(b) where it crosses the 157/337 line through Howland: distance along the line, + = NNW of the island.

Scenarios for what the navigator knew:
  forecast/no-fix   wind belief = the Fleet Air Base forecast (ESE 13 kt to 165 E, then ENE 18 kt); no fix after Nukumanu
  forecast/fix      same belief; one star fix (sd 10 nm) at a random time 1100-1400 GMT (before the reported overcast)
  measured/fix      at that fix he also learns the true mean wind so far (+/- 4 kt per component) and uses it afterwards
  forecast/late-fix same as forecast/fix but the fix comes 1600-1700 GMT (after "partly cloudy" at 1623)
Run fetch_20cr.py first. Writes out/lateral.json, out/lateral.png"""
import os, json
import numpy as np
import winds
from common import *

O = winds.O; rng = np.random.default_rng(157337); N = 20000; DT = 0.1
HOW = PLACES["Howland"]
OBJ = {"ontario": ONTARIO, "steamer": (-1.67, 167.28), "nauru": (-0.53, 166.92)}   # ships at 1030 GMT (R10) and Nauru island
if os.environ.get("STEAMER_POS") == "r54": OBJ["steamer"] = (-1.5154, 167.1427)   # from the ship's own course and speed (R54, check_r54.py)

def fc_wind(lon):
    """forecast wind as (u, v) in kt: ESE (112.5) 13.5 kt west of 165 E, ENE (67.5) 18 kt east of it"""
    d = np.where(lon < 165.0, 112.5, 67.5); s = np.where(lon < 165.0, 13.5, 18.0)
    return -s * np.sin(np.radians(d)), -s * np.cos(np.radians(d))

def step(lat, lon, vx, vy):
    lat2 = lat + vy * DT / 60.0; lon2 = lon + vx * DT / (60.0 * np.cos(np.radians(lat)))
    return lat2, lon2

def line_coord(lat, lon):
    """(across, along) in nm relative to Howland for the 157/337 line: across + = east of the line, along + = toward 337 (NNW)"""
    x = (lon - HOW[1]) * 60 * np.cos(np.radians(HOW[0])); y = (lat - HOW[0]) * 60
    a = np.radians(337.0); ux, uy = np.sin(a), np.cos(a)
    return x * uy - y * ux, x * ux + y * uy

def run(scen, t0=6.2, tas_mu=136.0, tas_sd=4.0, detail=False, v_bias=0.0, via=None, start=None, speedup_sd=0.0, speedup_mu=0.0):
    start = P0718_DM if start is None else start
    lat = np.full(N, start[0]); lon = np.full(N, start[1]); blat, blon = lat.copy(), lon.copy()
    tas = rng.normal(tas_mu, tas_sd, N); eu = rng.normal(0, 4.0, N); ev = rng.normal(v_bias, 4.0, N)
    t_fix = rng.uniform(16, 17, N) if "late" in scen else rng.uniform(11, 14, N)
    has_fix = "no-fix" not in scen
    bu_m = np.zeros(N); bv_m = np.zeros(N); learned = np.zeros(N, bool)
    sum_u = np.zeros(N); sum_v = np.zeros(N); n_acc = 0
    frozen = np.zeros(N, bool); hdg_hold = np.zeros(N)
    done = np.zeros(N, bool); along = np.full(N, np.nan); t_cross = np.full(N, np.nan); snap = {}
    t = t0
    cpa = {k: np.full(N, 1e9) for k in OBJ}; t_cpa = {k: np.full(N, np.nan) for k in OBJ}
    dtas = rng.normal(speedup_mu, speedup_sd, N) if speedup_sd > 0 else np.zeros(N)   # change of airspeed after 1030 GMT
    sped = False
    while t < 24 and not done.all():
        globals()["NOW"] = t                                            # lets a believed-wind function depend on time
        if not sped and t >= 10.5: tas = tas + dtas; sped = True
        hpa = ft_to_hpa(np.full(N, float(winds.alt_profile(t))))
        u = winds.sample(winds.U, np.full(N, t), lat, lon, hpa) * MS_TO_KT + eu
        v = winds.sample(winds.V, np.full(N, t), lat, lon, hpa) * MS_TO_KT + ev
        sum_u += u; sum_v += v; n_acc += 1
        fu, fv = fc_wind(blon)
        bu = np.where(learned, bu_m, fu); bv = np.where(learned, bv_m, fv)
        if via is None: tgt_lat, tgt_lon = HOW[0], HOW[1]
        else:                                                             # steer for a waypoint first, then for Howland
            before = blon < via[1] - 0.15
            tgt_lat = np.where(before, via[0], HOW[0]); tgt_lon = np.where(before, via[1], HOW[1])
        crs = np.radians(gc_bearing(blat, blon, tgt_lat, tgt_lon))
        cross_b = bu * np.cos(crs) - bv * np.sin(crs)                     # believed wind pushing right of course
        hdg_new = crs - np.arcsin(np.clip(cross_b / tas, -1, 1))          # crab into the believed wind
        near = line_coord(blat, blon)[0] > -60.0                          # believed position close to the line: hold heading,
        hdg = np.where(near & frozen, hdg_hold, hdg_new)                  # the dawn sun line now governs east-west progress
        hdg_hold = np.where(near & ~frozen, hdg_new, hdg_hold); frozen |= near
        ax, ay = tas * np.sin(hdg), tas * np.cos(hdg)
        nlat, nlon = step(lat, lon, ax + u, ay + v); nblat, nblon = step(blat, blon, ax + bu, ay + bv)
        a0, _ = line_coord(lat, lon); a1, al1 = line_coord(nlat, nlon)
        hit = (~done) & (a0 < 0) & (a1 >= 0)
        along[hit] = al1[hit]; t_cross[hit] = round(t + DT, 6); done |= hit   # rounded so that '<= 19.3' includes the 1918 step
        lat, lon, blat, blon = nlat, nlon, nblat, nblon; t += DT
        if abs(t - 10.5) < DT / 2: snap = dict(lat=lat.copy(), lon=lon.copy(), hdg=np.degrees(hdg) % 360)
        if t < 14:
            for k, p in OBJ.items():
                dk = gc_dist(lat, lon, *p); m = dk < cpa[k]; cpa[k][m] = dk[m]; t_cpa[k][m] = t
        if has_fix:
            f = (t_fix >= t - DT) & (t_fix < t)
            if f.any():
                blat[f] = lat[f] + rng.normal(0, 10, f.sum()) / 60.0; blon[f] = lon[f] + rng.normal(0, 10, f.sum()) / 60.0
                if scen.startswith("measured"):
                    bu_m[f] = sum_u[f] / n_acc + rng.normal(0, 4, f.sum()); bv_m[f] = sum_v[f] / n_acc + rng.normal(0, 4, f.sum()); learned[f] = True
    q = lambda x: [round(float(z), 1) for z in np.nanpercentile(x, [5, 25, 50, 75, 95])]
    ok = ~np.isnan(along); al = along[ok]
    res = dict(scenario=scen, start_gmt_h=t0, cruise_tas_kt=tas_mu, share_reaching_line=round(float(ok.mean()), 3), crosses_line_gmt_h=q(t_cross),
               nm_along_line_from_howland_plus_is_NNW=q(al), share_NNW_of_howland=round(float(np.mean(al > 0)), 3),
               share_within_20nm_of_howland=round(float(np.mean(np.abs(al) < 20)), 3), share_beyond_40nm_NNW=round(float(np.mean(al > 40)), 3),
               share_beyond_40nm_SSE=round(float(np.mean(al < -40)), 3))
    if snap:
        for nm, p in OBJ.items():
            d = gc_dist(snap["lat"], snap["lon"], *p); rel = (gc_bearing(snap["lat"], snap["lon"], *p) - gc_bearing(snap["lat"], snap["lon"], *HOW) + 180) % 360 - 180
            res[f"at_1030_{nm}_range_nm"] = q(d); res[f"at_1030_{nm}_deg_off_nose"] = q(rel)
            res[f"at_1030_{nm}_within_35nm_and_45deg"] = round(float(np.mean((d < 35) & (np.abs(rel) < 45))), 4)
    for k in OBJ:
        res[f"closest_pass_{k}_nm"] = q(cpa[k]); res[f"closest_pass_{k}_gmt_h"] = q(t_cpa[k])
        for lim in (10, 20, 35): res[f"share_passing_within_{lim}nm_of_{k}"] = round(float(np.mean(cpa[k] < lim)), 4)
    if detail: return dict(snap=snap, dtas=dtas, tas=tas - dtas, cpa=cpa, t_cpa=t_cpa, t_cross=t_cross, along=along)
    return res, along

def main():
    out = []; keep = {}
    for scen in ("forecast/no-fix", "forecast/fix", "measured/fix", "forecast/late-fix"):
        r, a = run(scen); out.append(r); keep[scen] = a; print(json.dumps(r))
    r, a = run("forecast/fix (position current at 0718, 128 kt)", t0=7.3, tas_mu=128.0); out.append(r); print(json.dumps(r))
    # sensitivity (R28): the Nauru pilot balloon of 2030 GMT 1 July had about 3 kt less northward wind than 20CRv3
    for scen in ("forecast/no-fix", "forecast/fix", "measured/fix"):
        r, a = run(scen, v_bias=-3.0); r["scenario"] = scen + " | wind 3 kt less northward (Nauru balloon, R28)"; out.append(r); print(json.dumps(r))
    json.dump(out, open(os.path.join(O, "lateral.json"), "w"), indent=1)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 4))
    for k, a in keep.items(): ax.hist(a[~np.isnan(a)], bins=np.arange(-150, 151, 5), histtype="step", label=k, density=True)
    ax.axvline(0, color="k", lw=0.6); ax.set_xlabel("where the aircraft meets the 157/337 line: nm from Howland (+ = NNW, - = SSE toward Baker and Gardner)"); ax.legend(fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(O, "lateral.png"), dpi=110)

if __name__ == "__main__":
    main()
