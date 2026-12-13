#!/usr/bin/env python3
"""Itasca's smoke: how much wider did it make the target?

Itasca's deck log has her drifting just west of Howland and "laying down heavy smoke" from 0614 ship's time
(1744 GMT); Thompson's transcript says the smoke stretched for ten miles. Smoke drifts downwind. The reanalysis
wind at Howland that morning (20CRv3, 1,000 ft, from the cobalt folder) blew from 085 degrees at 14.5 kt, so
the smoke lay toward 265 degrees. The aircraft was coming in on about 078 degrees, that is, from 258 degrees.
A smoke line pointing back up the aircraft's own track adds length to the target, not width, and the
aircraft's error was sideways (north or south along the 157/337 line).

For each flight draw (inbound on 078 to the point where it meets the line): the closest it comes to the island,
and to the island or any part of the smoke. Smoke lengths 5, 10 and 20 nm; wind direction drawn from the
reanalysis spread. For comparison, the same smoke laid across the track. Writes out/smoke.json"""
import os, sys, json
import numpy as np

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt"); sys.path.insert(0, COB)
os.environ.pop("STEAMER_POS", None)
import sighting2d

def main():
    rng = np.random.default_rng(1744); R = sighting2d.draws(); ok = ~np.isnan(R["t_cross"]); al = R["along"][ok]; pick = rng.choice(len(al), 40000, replace=False); al = al[pick]; n = len(al)
    w = [x for x in json.load(open(os.path.join(COB, "out", "winds_summary.json")))["howland_winds"] if x["alt_ft"] == 1000 and x["gmt"] == 19.2][0]
    uu = w["u_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); vv = w["v_kt"] + rng.normal(0, w["spread_kt"] / 1.414, n); pdir = np.degrees(np.arctan2(uu, vv)) % 360     # where the smoke drifts to
    u337 = np.array([np.sin(np.radians(337)), np.cos(np.radians(337))]); u078 = np.array([np.sin(np.radians(78)), np.cos(np.radians(78))])
    s = np.arange(0, 80.5, 0.5); px = al[:, None] * u337[0] - s[None, :] * u078[0]; py = al[:, None] * u337[1] - s[None, :] * u078[1]      # the inbound track, last 80 nm
    d_island = np.hypot(px, py).min(1)
    out = dict(wind=dict(from_deg=w["from_deg"], kt=w["kt"], spread_kt=w["spread_kt"]), smoke_drifts_toward_deg_p5_p50_p95=[round(float(x)) for x in np.percentile(pdir, [5, 50, 95])], aircraft_comes_from_deg=258, draws=n,
               nm_along_line_where_met_p5_p50_p95=[round(float(x)) for x in np.percentile(al, [5, 50, 95])], cases={})
    def with_smoke(L, direction):
        best = d_island.copy(); c = np.radians(direction)
        for q in np.arange(1.0, L + 0.01, 1.0):
            best = np.minimum(best, np.hypot(px - (q * np.sin(c))[:, None], py - (q * np.cos(c))[:, None]).min(1))
        return best
    for L in (5, 10, 20):
        d_s = with_smoke(L, pdir); d_x = with_smoke(L, np.full(n, 337.0)); half = with_smoke(L / 2, np.full(n, 337.0)); half = np.minimum(half, with_smoke(L / 2, np.full(n, 157.0)))
        e = dict(extra_width_across_track_nm_p5_p50_p95=[round(float(x), 1) for x in np.percentile(L * np.abs(np.sin(np.radians(pdir - 258))), [5, 50, 95])])
        for Rv in (5, 10, 15, 20):
            e[f"passes_within_{Rv}_nm"] = dict(island_alone=round(float((d_island <= Rv).mean()), 3), island_or_smoke_as_the_wind_laid_it=round(float((d_s <= Rv).mean()), 3), smoke_laid_across_the_track_one_way=round(float((d_x <= Rv).mean()), 3), smoke_laid_across_the_track_centred=round(float((half <= Rv).mean()), 3))
        out["cases"][f"{L} nm of smoke"] = e; print(L, e)
    json.dump(out, open(os.path.join(O, "smoke.json"), "w"), indent=1); print({k: v for k, v in out.items() if k != "cases"})

if __name__ == "__main__":
    main()
