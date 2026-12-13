#!/usr/bin/env python3
"""Own re-run of R54 (Butter): the raw ICOADS IMMA1 records of logbook 379140 carry the ship's own course
and speed in the supplemental attachment (the original UK Met Office card image). Prints the core course
and speed codes (DS, VS: columns 43-44 of the IMMA core) and the card image for 1-4 July 1937, then
projects the 0000 GMT 2 July position 10.5 h along the logged course and speed. Needs fetch_icoads.py."""
import gzip, os, re, json
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); g = Geod(ellps="WGS84"); NAURU = (-0.533, 166.917); rows = []
with gzip.open(os.path.join(H, "data", "IMMA1_R3.1.0_1937-07.gz"), "rt", encoding="latin-1") as f:
    for l in f:
        if l[34:43].strip() != "379140" or l[0:6] != "1937 7" or int(l[6:8]) > 4: continue
        i = l.find("99 0 ");                                   # supplemental attachment: id 99, length 0 (to end of line)
        supp = l[i + 5:].rstrip("\n") if i > 0 else ""
        rows.append(dict(day=int(l[6:8]), hour=int(l[8:12]) / 100, lat=int(l[12:17]) / 100, lon=int(l[17:23]) / 100, DS=l[42], VS=l[43], uid=l[108 + 4:108 + 10] if len(l) > 120 else "", card=supp))
for r in rows: print(r["day"], r["hour"], r["lat"], r["lon"], "DS", r["DS"], "VS", r["VS"], "| card:", r["card"][:60])
r = [x for x in rows if x["day"] == 2 and x["hour"] == 0][0]; m = re.search(r"(\d\d)(\d\d)S(\d\d\d)(\d\d)E\s+(\d{3})(\d{2})", r["card"])
lat0, lon0 = -(int(m.group(1)) + int(m.group(2)) / 60), int(m.group(3)) + int(m.group(4)) / 60; crs, kt = int(m.group(5)), int(m.group(6))
lon1, lat1, _ = g.fwd(lon0, lat0, crs, 10.5 * kt * 1852.0); az, _, d = g.inv(lon1, lat1, NAURU[1], NAURU[0])
out = dict(card_position=(round(lat0, 4), round(lon0, 4)), course_deg=crs, speed_kt=kt, position_1030_gmt=(round(lat1, 4), round(lon1, 4)), nm_from_nauru=round(d / 1852.0, 1), nauru_bears_deg=round(az % 360, 1),
           eta_nauru_gmt_h_2_july=round(10.5 + d / 1852.0 / kt, 2))
print(json.dumps(out)); json.dump(out, open(os.path.join(H, "out", "check_r54.json"), "w"), indent=1)
