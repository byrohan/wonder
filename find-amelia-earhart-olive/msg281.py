#!/usr/bin/env python3
"""How much is the number in the "281 north" message worth?

On the night of 4-5 July 1937 Navy Radio Wailupe logged fragments of code on 3105 kHz: "281 north Howland call
KHAQQ beyond north don't hold with us much longer above water shut off". The Navy read it as 281 miles north
of Howland and searched there. The Gardner account reads 281 as the island's distance from the equator
(4 deg 40.5 min S = 280.5 nautical miles). This script counts how many ways a number can match an island.

Islands: every island and atoll within 1,000 nm of Howland in the list below (coordinates from Wikipedia).
Readings of a number N: (a) nautical miles from the equator, north or south; (b) nautical or (c) statute miles
from Howland; (d) true bearing from Howland to the island, or (e) from the island to Howland.
A match is within 3 units. Writes out/msg281.json"""
import os, json, math
import requests

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data", "wiki"); O = os.path.join(H, "out")
TITLES = ["Nikumaroro", "McKean Island", "Kanton Island", "Enderbury Island", "Birnie Island", "Rawaki Island", "Manra Island", "Orona", "Howland Island", "Baker Island", "Makin (islands)", "Butaritari", "Marakei", "Abaiang", "Tarawa", "Maiana",
          "Abemama", "Kuria (islands)", "Aranuka", "Nonouti", "Tabiteuea", "Beru Island", "Nikunau", "Onotoa", "Tamana, Kiribati", "Arorae", "Banaba", "Nauru", "Mili Atoll", "Jaluit Atoll", "Ebon Atoll", "Namdrik Atoll", "Kili Island", "Arno Atoll",
          "Majuro", "Knox Atoll", "Ailinglaplap Atoll", "Maloelap Atoll", "Aur Atoll", "Nanumea", "Nanumanga", "Niutao", "Nui (atoll)", "Vaitupu", "Nukufetau", "Funafuti", "Nukulaelae", "Niulakita", "Atafu", "Nukunonu", "Fakaofo", "Jarvis Island",
          "Palmyra Atoll", "Kingman Reef", "Teraina", "Tabuaeran", "Kiritimati", "Swains Island"]
TOL = 3

def coords():
    p = os.path.join(D, "islands.json")
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True); out = {}
        for i in range(0, len(TITLES), 20):
            r = requests.get("https://en.wikipedia.org/w/api.php", params=dict(action="query", prop="coordinates", coprimary="primary", colimit="max", redirects=1, format="json", titles="|".join(TITLES[i:i + 20])), headers={"User-Agent": "research-script/1.0"}, timeout=60).json()
            for pg in r["query"]["pages"].values():
                if pg.get("coordinates"): out[pg["title"]] = (pg["coordinates"][0]["lat"], pg["coordinates"][0]["lon"])
        json.dump(out, open(p, "w"), indent=1)
    return json.load(open(p))

def dist_brg(a, b):
    p1, p2 = math.radians(a[0]), math.radians(b[0]); dl = math.radians(b[1] - a[1]); x = math.sin(p1) * math.sin(p2) + math.cos(p1) * math.cos(p2) * math.cos(dl)
    d = math.degrees(math.acos(max(-1, min(1, x)))) * 60; br = math.degrees(math.atan2(math.sin(dl) * math.cos(p2), math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl))) % 360; return d, br

def main():
    C = coords(); how = C["Howland Island"]; rows = []
    for name, (la, lo) in sorted(C.items()):
        if name == "Howland Island": continue
        d, br = dist_brg(how, (la, lo)); back = dist_brg((la, lo), how)[1]
        if d > 1000: continue
        rows.append(dict(island=name, lat=la, lon=lo, nm_from_howland=round(d, 1), readings={"nm from equator (%s)" % ("N" if la >= 0 else "S"): abs(la) * 60, "nm from Howland": d, "statute miles from Howland": d * 1.15078, "bearing from Howland": br, "bearing to Howland": back}))
    print(len(rows), "islands within 1,000 nm of Howland")
    hits = [(r["island"], k, round(v, 1), r["nm_from_howland"]) for r in rows for k, v in r["readings"].items() if abs(v - 281) <= TOL]; print("matches to 281:", hits)
    def covered(sel_rows, keys, lo=100, hi=400):
        s = set()
        for r in sel_rows:
            for k, v in r["readings"].items():
                if k.split(" (")[0] in keys: s.update(n for n in range(lo, hi + 1) if abs(v - n) <= TOL)
        return len(s) / (hi - lo + 1)
    allk = ("nm from equator", "nm from Howland", "statute miles from Howland", "bearing from Howland", "bearing to Howland"); gard = [r for r in rows if r["island"] == "Nikumaroro"]; near = [r for r in rows if r["nm_from_howland"] <= 700]
    out = dict(islands=len(rows), tolerance=TOL, matches_to_281=[dict(island=a, reading=b, value=c, nm_from_howland=d) for a, b, c, d in hits],
               share_of_numbers_100_to_400_matching={"Gardner, distance from the equator only": round(covered(gard, ("nm from equator",)), 3), "Gardner, any of five readings": round(covered(gard, allk), 3),
                                                     "any island within 700 nm, distance from the equator only": round(covered(near, ("nm from equator",)), 3), "any island within 700 nm, any of five readings": round(covered(near, allk), 3),
                                                     "any island within 1,000 nm, distance from the equator only": round(covered(rows, ("nm from equator",)), 3), "any island within 1,000 nm, any of five readings": round(covered(rows, allk), 3)},
               gardner=gard[0] if gard else None)
    ter = C.get("Teraina"); out["note_teraina"] = dict(lat=ter[0], nm_north_of_equator=round(ter[0] * 60, 1), nm_from_howland=round(dist_brg(how, ter)[0])) if ter else None
    # the tide over the reef strip while the message was being copied (1130-1230 GMT, 5 July)
    import pandas as pd
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]; out["water_over_reef_strip_5_july"] = {}
    for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r["msl_1937_about_record_mean_m"])):
        out["water_over_reef_strip_5_july"][name] = {hh: round(float(max(t[f"1937-07-05 {hh}"] + d - z, 0)), 2) for hh in ("10:00", "11:00", "11:30", "12:00", "12:30", "13:00", "15:00")}
    print(json.dumps(out["share_of_numbers_100_to_400_matching"], indent=1)); print(out["note_teraina"]); print(out["water_over_reef_strip_5_july"])
    json.dump(out, open(os.path.join(O, "msg281.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
