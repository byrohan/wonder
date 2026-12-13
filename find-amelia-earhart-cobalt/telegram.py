#!/usr/bin/env python3
"""The Sydney telegram of 3 July 1937 against the steamer's logbook, and a test of a track by way of Nauru.

1. Pulls the telegram (State Department, from Doyle, Sydney; Jacobson database MSG8.PDF) that reports
   "A SHIP IN SIGHT AHEAD", "at least 60 miles south of Nauru", "since identified as steamer Myrtlebank
   which arrived Nauru daybreak today", and Nauru's 30 June message about its new light (MSG7.PDF).
2. Checks the two facts in it against ICOADS ship 379140: where the ship was at 1030 GMT, and when it
   would reach Nauru compared with daybreak there.
3. Re-runs the 2-D sighting test (sighting2d.py) with the aircraft steering first for a point S nm due
   south of Nauru, then for Howland: how often does it pass within 12 nm of each ship at 1015-1115 GMT,
   when does it meet the 157/337 line, and what does the dog-leg cost?
Needs fetch_icoads.py, fetch_20cr.py, winds.py and celestial.py to have run. Writes out/telegram.json"""
import os, re, json, sys, time
import numpy as np, pandas as pd, requests
from skyfield.api import Loader, wgs84
from skyfield import almanac
import sighting2d
from common import *

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); T = os.path.join(H, "data", "tighar"); os.makedirs(T, exist_ok=True)
BASE = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/"
NAURU = (-(32/60), 166 + 55/60); HOW = PLACES["Howland"]; STEAMER = (-1.67, 167.28)

def pdf_text(fn):
    import pymupdf
    p = os.path.join(T, fn)
    if not os.path.exists(p):
        r = requests.get(BASE + fn, headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content); time.sleep(1.5)
    return "\n".join(pg.get_text() for pg in pymupdf.open(p))

def main():
    out = {}
    t8 = re.sub(r"\s+", " ", pdf_text("MSG8.PDF")); t7 = re.sub(r"\s+", " ", pdf_text("MSG7.PDF"))
    m = re.search(r"GOVT STATE SECSTATE WASHINGTON: AMALGAMATED WIRELESS.*?DOYLE SYDNEY", t8); out["telegram_sydney_3_july"] = m.group(0) if m else None
    m = re.search(r"THE FOLLOWING FROM NARAU STOP.*?WITH TIMES", t7); out["nauru_light_message_30_june"] = m.group(0) if m else None
    print(out["telegram_sydney_3_july"], "\n", out["nauru_light_message_30_june"])
    # 2. logbook against telegram
    d = pd.read_csv(os.path.join(O, "icoads_1937_box.csv"), dtype={"ID": str}); s = d[d.ID.fillna("").str.startswith("37914")]
    a = s[(s.MO == 7) & (s.DY == 1) & (s.HR == 18)].iloc[0]; b = s[(s.MO == 7) & (s.DY == 2) & (s.HR == 0)].iloc[0]
    sp = float(gc_dist(a.LAT, a.LON360, b.LAT, b.LON360)) / 6.0; to_nauru = float(gc_dist(b.LAT, b.LON360, *NAURU))
    dr = gc_dest(b.LAT, b.LON360, float(gc_bearing(b.LAT, b.LON360, *NAURU)), sp * 10.5); dr = (float(dr[0]), float(dr[1]))
    rng = float(gc_dist(*dr, *NAURU)); brg = float(gc_bearing(*NAURU, *dr))
    load = Loader(os.path.join(H, "data")); ts = load.timescale(); eph = load("de421.bsp")
    f = almanac.dark_twilight_day(eph, wgs84.latlon(*NAURU)); tt, ev = almanac.find_discrete(ts.utc(1937, 7, 2, 12), ts.utc(1937, 7, 2, 23), f)
    tw = {almanac.TWILIGHTS[int(e)]: round((x.utc_datetime().hour + x.utc_datetime().minute / 60), 2) for x, e in zip(tt, ev)}
    out["logbook_vs_telegram"] = dict(ship_speed_kt=round(sp, 2), dr_position_1030_gmt=[round(dr[0], 3), round(dr[1], 3)], nm_from_nauru=round(rng, 1), bearing_from_nauru=round(brg, 1),
        nm_south_of_nauru=round((NAURU[0] - dr[0]) * 60, 1), statute_miles_south=round((NAURU[0] - dr[0]) * 60 * 1.15078, 1), nm_to_nauru_at_00_gmt=round(to_nauru, 1),
        eta_nauru_gmt_h_2_july=round(to_nauru / sp, 2), nauru_twilight_phase_begins_gmt_h_2_july=tw,
        note="twilight keys: the phase that begins at that GMT hour on 2 July (3 July local); 'Day' = sunrise")
    print(json.dumps(out["logbook_vs_telegram"], indent=1))
    # 3. a track by way of Nauru
    direct = float(gc_dist(*P0718_DM, *HOW)); q = lambda x: [round(float(z), 2) for z in np.nanpercentile(x, [5, 50, 95])]; rows = []
    for S in (None, 120, 90, 60, 30, 0):
        via = None if S is None else (NAURU[0] - S / 60.0, NAURU[1])
        R = sighting2d.draws(via=via); g = {}
        for ship, c, tc in (("ontario", R["cpa_o"], R["tc_o"]), ("steamer", R["cpa_s"], R["tc_s"])):
            g[ship] = (c < 12) & (tc >= 10.25) & (tc <= 11.25)
        e = dict(aim_point="direct to Howland" if S is None else f"{S} nm south of Nauru",
                 extra_track_nm=0.0 if S is None else round(float(gc_dist(*P0718_DM, *via) + gc_dist(*via, *HOW)) - direct, 1),
                 share_passing_ontario=round(float(g["ontario"].mean()), 4), share_passing_steamer=round(float(g["steamer"].mean()), 4),
                 share_on_line_by_1918=round(float(np.nanmean(R["t_cross"] <= 19.3)), 4))
        for ship in g:
            if g[ship].sum() >= 30:
                e[f"{ship}_draws_meet_line_gmt_h"] = q(R["t_cross"][g[ship]]); e[f"{ship}_draws_on_line_by_1918"] = round(float(np.nanmean(R["t_cross"][g[ship]] <= 19.3)), 4)
                e[f"{ship}_draws_tas_kt"] = q(R["tas"][g[ship]]); e[f"{ship}_draws_at_nukumanu_position_gmt_h"] = q(R["t0"][g[ship]])
        rows.append(e); print(json.dumps(e))
    out["track_by_way_of_nauru"] = rows
    json.dump(out, open(os.path.join(O, "telegram.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
