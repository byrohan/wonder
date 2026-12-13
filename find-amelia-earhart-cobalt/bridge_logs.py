#!/usr/bin/env python3
"""Hourly bridge-log winds of USS Ontario and USCGC Itasca (Jacobson database transcription, WEATHER.PDF
on tighar.org) against the 20CRv3 10 m wind at the same place and hour, 30 June - 4 July 1937.
A third check of the reanalysis after the ICOADS ships (ships.py) and the Nauru balloon (check_r28.py),
and the only hourly one. Also prints the sky at Howland through the morning of 2 July.
Run fetch_20cr.py and check_r31.py (which downloads the PDF) first. Writes out/bridge_logs.json"""
import os, re, json
import numpy as np, pymupdf
import winds
from common import *

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
P16 = ["n", "nxe", "nne", "nexn", "ne", "nexe", "ene", "exn", "e", "exs", "ese", "sexe", "se", "sexs", "sse", "sxe",
       "s", "sxw", "ssw", "swxs", "sw", "swxw", "wsw", "wxs", "w", "wxn", "wnw", "nwxw", "nw", "nwxn", "nnw", "nxw"]
DEG = {p: i * 11.25 for i, p in enumerate(P16)}
HOW = PLACES["Howland"]

def main():
    U10, V10 = winds.load("u10_mean"), winds.load("v10_mean")
    rows = []
    for pg in pymupdf.open(os.path.join(H, "data", "tighar", "WEATHER.PDF")):
        for l in pg.get_text().splitlines():
            m = re.match(r"\s*(ONTARIO|ITASCA)\s+(1937\d{8})\s", l)
            if not m: continue
            f = l.split(); ii = [k for k, x in enumerate(f) if re.fullmatch(r"1937\d{8}", x)]
            if len(ii) < 2: continue
            i = ii[1]
            if len(f) < i + 12 or f[i+3] not in DEG: continue
            z = f[1]; day = int(z[6:8]) if z[4:6] == "07" else int(z[6:8]) - 30; h = (day - 2) * 24 + int(z[8:10]) + int(z[10:12]) / 60
            lat, lon = float(f[i+1]), float(f[i+2])
            if lat == 0 and lon == 0: lat, lon = HOW[0], HOW[1] % 360                   # Itasca lying off Howland
            if not (-36 <= h <= 60 and -15 < lat < 11 and 141 < lon < 189): continue
            u = float(winds.sample(U10, [h], [lat], [lon], None)[0]) * MS_TO_KT; v = float(winds.sample(V10, [h], [lat], [lon], None)[0]) * MS_TO_KT
            d, s = wind_from(u, v)
            rows.append(dict(ship=m.group(1), z=z, lat=lat, lon=lon, logged_deg=DEG[f[i+3]], logged_kt=int(f[i+4]), cr_deg=float(d), cr_kt=float(s), wx=f[i+9], tenths=int(f[-4]), vis=int(f[-3])))
    out = {}
    for ship in ("ONTARIO", "ITASCA"):
        r = [x for x in rows if x["ship"] == ship]; dd = np.array([(x["cr_deg"] - x["logged_deg"] + 180) % 360 - 180 for x in r])
        lk = np.array([x["logged_kt"] for x in r]); ck = np.array([x["cr_kt"] for x in r])
        lu = np.mean([-x["logged_kt"] * np.sin(np.radians(x["logged_deg"])) for x in r]); lv = np.mean([-x["logged_kt"] * np.cos(np.radians(x["logged_deg"])) for x in r])
        cu = np.mean([-x["cr_kt"] * np.sin(np.radians(x["cr_deg"])) for x in r]); cv = np.mean([-x["cr_kt"] * np.cos(np.radians(x["cr_deg"])) for x in r])
        out[ship] = dict(hours=len(r), first=r[0]["z"], last=r[-1]["z"], direction_20cr_minus_logged_deg=dict(mean=round(float(dd.mean()), 1), median=round(float(np.median(dd)), 1), sd=round(float(dd.std()), 1)),
                         logged_kt_mean=round(float(lk.mean()), 1), cr20_kt_mean=round(float(ck.mean()), 1), mean_vector_logged_from_deg_kt=[round(float(wind_from(lu, lv)[0]), 1), round(float(np.hypot(lu, lv)), 1)],
                         mean_vector_20cr_from_deg_kt=[round(float(wind_from(cu, cv)[0]), 1), round(float(np.hypot(cu, cv)), 1)], northward_component_20cr_minus_logged_kt=round(float(cv - lv), 1))
        print(ship, json.dumps(out[ship]))
    def vec(r, a, b):
        return wind_from(np.mean([-x[b] * np.sin(np.radians(x[a])) for x in r]), np.mean([-x[b] * np.cos(np.radians(x[a])) for x in r]))
    for ship in ("ONTARIO", "ITASCA"):                                               # the hours of the flight only
        r = [x for x in rows if x["ship"] == ship and x["z"].startswith("19370702") and int(x["z"][8:10]) <= 20]
        lg, cr = vec(r, "logged_deg", "logged_kt"), vec(r, "cr_deg", "cr_kt")
        nl = np.mean([-x["logged_kt"] * np.cos(np.radians(x["logged_deg"])) for x in r]); nc = np.mean([-x["cr_kt"] * np.cos(np.radians(x["cr_deg"])) for x in r])
        out[ship]["flight_hours_2_july_00_to_20_gmt"] = dict(hours=len(r), logged_from_deg_kt=[round(float(lg[0]), 1), round(float(lg[1]), 1)], cr20_from_deg_kt=[round(float(cr[0]), 1), round(float(cr[1]), 1)],
                                                            northward_component_20cr_minus_logged_kt=round(float(nc - nl), 1))
        print(ship, "flight hours", json.dumps(out[ship]["flight_hours_2_july_00_to_20_gmt"]))
    out["itasca_sky_2_july_gmt"] = [dict(z=x["z"][6:], wx=x["wx"], cloud_tenths=x["tenths"], vis_nm=x["vis"], wind_from=x["logged_deg"], kt=x["logged_kt"]) for x in rows if x["ship"] == "ITASCA" and x["z"].startswith("19370702") and int(x["z"][8:10]) >= 12]
    for x in out["itasca_sky_2_july_gmt"]: print(x)
    json.dump(out, open(os.path.join(O, "bridge_logs.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
