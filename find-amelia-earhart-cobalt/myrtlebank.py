#!/usr/bin/env python3
"""Is ICOADS logbook ship 379140 the Myrtlebank? Compares the logbook voyage (out/ships_wide.json, made by
ships_wide.py from ICOADS R3.1) with three facts reported for the Myrtlebank in 1937 New Zealand
newspapers (Papers Past; taken from search-engine summaries, the archive refuses scripted reading, so
they have not been read at first hand here):
  left Auckland for Nauru on 24 June; left Nauru on 3 July for Lyttelton (due 11 July).
Writes out/myrtlebank.json"""
import json, os
from datetime import datetime, timedelta
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); g = Geod(ellps="WGS84"); nm = lambda a, b: g.inv(a[1], a[0], b[1], b[0])[2] / 1852.0
AUCKLAND, NAURU, LYTTELTON = (-36.84, 174.77), (-0.533, 166.917), (-43.61, 172.72)
v = json.load(open(os.path.join(H, "out", "ships_wide.json")))["nauru_ship_voyage"]; tr = v["track"]; kt = v["speed_kt_median"]
T = lambda r: datetime.strptime(r["when"], "%Y-%m-%d %H:%MZ"); P = lambda r: (r["lat"], r["lon"])
first, last = tr[0], tr[-1]
before = [r for r in tr if T(r) <= datetime(1937, 7, 2, 0)][-1]; after = [r for r in tr if T(r) > datetime(1937, 7, 2, 0)][0]
out = dict(
    logbook_first_report=first["when"], nm_from_auckland=round(nm(P(first), AUCKLAND)), left_auckland_about=str(T(first) - timedelta(hours=nm(P(first), AUCKLAND) / kt)) + "Z",
    last_report_before_nauru=before["when"], nm_south_of_nauru_then=round(nm(P(before), NAURU)), arrives_nauru_about=str(T(before) + timedelta(hours=nm(P(before), NAURU) / kt)) + "Z",
    first_report_after_nauru=after["when"], nm_from_nauru_then=round(nm(P(after), NAURU)), left_nauru_about=str(T(after) - timedelta(hours=nm(P(after), NAURU) / kt)) + "Z",
    logbook_last_report=last["when"], last_position=P(last), nm_to_lyttelton=round(nm(P(last), LYTTELTON)), reaches_lyttelton_about=str(T(last) + timedelta(hours=nm(P(last), LYTTELTON) / kt)) + "Z",
    reports=len(tr), median_speed_kt=kt,
    newspapers=dict(left_auckland_for_nauru="24 June 1937", left_nauru_for_lyttelton="3 July 1937 (due 11 July)", read_at_first_hand=False))
print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(H, "out", "myrtlebank.json"), "w"), indent=1)
