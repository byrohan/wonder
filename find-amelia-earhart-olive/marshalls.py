#!/usr/bin/env python3
"""Which ships do the 1937 marine weather logs place in the Marshall Islands in the days after 2 July?

ICOADS Release 3.1 (NOAA NCEI, public) holds every digitised ship weather report, including the Japanese
Kobe Collection of merchant-ship logs. The claim that the aircraft came down at Mili Atoll and was collected
by a Japanese ship is usually argued from memory and hearsay; this asks what a dataset built for climate
research happens to record. Lists every report 25 June - 31 July 1937 inside 0-16 N, 158-176 E, by deck
(collection) and ship, with the closest approach of each ship to Mili and Jaluit.
Writes out/marshalls_reports.csv and out/marshalls.json"""
import os, gzip, json, math
import pandas as pd, requests

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
BASE = "https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/"
FILES = ["IMMA1_R3.1.0_1937-06.gz", "IMMA1_R3.1.0_1937-07.gz"]
MILI = (6.13, 171.92); JALUIT = (5.92, 169.64); HOWLAND = (0.8067, 183.3833)
DECKS = {118: "Japanese Kobe Collection (1930-61)", 119: "Japanese Kobe Collection (2003 keying)", 762: "Japanese Kobe Collection (1998 keying)", 187: "Japanese whaling fleet", 192: "Deutsche Seewarte", 194: "British", 195: "US Navy ship logs",
         281: "US Navy monthly aerological record", 184: "British marine (1980 keying)", 204: "British marine (HM ships)", 215: "German marine", 705: "US merchant marine 1912-46", 706: "US merchant marine 1912-46", 707: "US merchant marine 1912-46", 116: "US merchant marine", 110: "US Navy marine", 150: "Pacific HSST Netherlands receipts", 151: "Pacific HSST German receipts", 152: "Pacific HSST UK receipts", 155: "Indian HSST", 156: "Atlantic HSST", 189: "Netherlands marine", 193: "Netherlands marine", 197: "Danish", 203: "South African whaling", 902: "UK Met Office GlobalWx", 201: "All Ships (1930 code) (1920-1949)", 202: "All Ships (1930 code) (1920-1949)", 216: "UK Marine Data Bank logbooks"}

def nm(a, b):
    p1, p2 = math.radians(a[0]), math.radians(b[0]); dl = math.radians(b[1] - a[1]); x = math.sin(p1) * math.sin(p2) + math.cos(p1) * math.cos(p2) * math.cos(dl)
    return math.degrees(math.acos(max(-1, min(1, x)))) * 60

def reports():
    for f in FILES:
        p = os.path.join(D, f)
        if not os.path.exists(p):
            os.makedirs(D, exist_ok=True); r = requests.get(BASE + f, headers={"User-Agent": "research-script/1.0"}, timeout=600); r.raise_for_status(); open(p, "wb").write(r.content)
        with gzip.open(p, "rt", encoding="latin-1") as fh:
            for line in fh:
                try: mo, dy = int(line[4:6]), int(line[6:8]); lat = int(line[12:17]) / 100; lon = int(line[17:23]) / 100
                except ValueError: continue
                lon = lon % 360
                if not (0 <= lat <= 16 and 158 <= lon <= 176) or (mo == 6 and dy < 25): continue
                hr = line[8:12].strip(); hr = int(hr) / 100 if hr else None; dck = sid = None; pos = 108
                while pos + 4 <= len(line):                      # walk the attachments to the one that carries the deck
                    try: ai, al = int(line[pos:pos + 2]), int(line[pos + 2:pos + 4])
                    except ValueError: break
                    if ai == 1: dck = int(line[pos + 10:pos + 13].strip() or 0); sid = int(line[pos + 13:pos + 16].strip() or 0); break
                    if al <= 0: break
                    pos += al
                w = line[50:53].strip(); d = line[46:49].strip(); slp = line[59:64].strip()
                yield dict(mo=mo, dy=dy, hr=hr, lat=lat, lon=lon, id=line[34:43].strip(), c1=line[43:45].strip(), deck=dck, sid=sid, wind_from=int(d) if d else None, wind_ms=int(w) / 10 if w else None, slp=int(slp) / 10 if slp else None,
                           nm_mili=round(nm((lat, lon), MILI)), nm_jaluit=round(nm((lat, lon), JALUIT)))

PLACES = {"Yokohama": (35.45, 139.65), "Palau": (7.33, 134.48), "Truk": (7.45, 151.85), "Ponape": (6.97, 158.20), "Kusaie": (5.32, 162.98), "Jaluit": (5.92, 169.64), "Mili": (6.13, 171.92), "Saipan": (15.2, 145.75),
          "Ocean Island": (-0.87, 169.53), "Nauru": (-0.53, 166.92), "Wellington": (-41.3, 174.8)}

def track(ship):
    """All June and July 1937 reports of one ship, and the gaps of 30 hours or more (time in port) with the nearest named place."""
    rows = []
    for f in FILES:
        with gzip.open(os.path.join(D, f), "rt", encoding="latin-1") as fh:
            for line in fh:
                if line[34:43].strip() != ship: continue
                hr = int(line[8:12].strip() or 0) / 100; rows.append((pd.Timestamp(1937, int(line[4:6]), int(line[6:8])) + pd.Timedelta(hours=hr), int(line[12:17]) / 100, (int(line[17:23]) / 100) % 360))
    rows.sort(); rows = [r for i, r in enumerate(rows) if not (0 < i < len(rows) - 1 and nm(r[1:], rows[i - 1][1:]) > 400 and nm(r[1:], rows[i + 1][1:]) > 400)]   # drop mis-keyed positions
    stops = []
    for a, b in zip(rows, rows[1:]):
        if (b[0] - a[0]).total_seconds() >= 30 * 3600:
            pl, dist = min(((k, nm(a[1:], v)) for k, v in PLACES.items()), key=lambda x: x[1])
            stops.append(dict(last_report_before=str(a[0])[:16], first_report_after=str(b[0])[:16], lat=a[1], lon=a[2], nearest_place=pl, nm=round(dist), moved_nm=round(nm(a[1:], b[1:]))))
    return dict(reports=[dict(gmt=str(t)[:16], lat=la, lon=lo) for t, la, lo in rows], stops=stops, easternmost_lon=max(r[2] for r in rows))

def main():
    os.makedirs(O, exist_ok=True); d = pd.DataFrame(list(reports())); d["when"] = [f"1937-{m:02d}-{y:02d} {int(h or 0):02d}:{int(round(((h or 0) % 1) * 60)):02d}" for m, y, h in zip(d.mo, d.dy, d.hr)]
    d = d.sort_values(["deck", "id", "when"]); d.to_csv(os.path.join(O, "marshalls_reports.csv"), index=False)
    out = dict(box="0-16 N, 158-176 E", dates="25 June - 31 July 1937", n_reports=int(len(d)), by_deck=[], ships=[])
    for dk, g in d.groupby("deck"): out["by_deck"].append(dict(deck=int(dk), name=DECKS.get(int(dk), "?"), n=int(len(g)), ids=int(g.id.nunique()), country_codes=sorted(set(g.c1) - {""})))
    for (dk, i), g in d.groupby(["deck", "id"]):
        a = g.loc[g.nm_mili.idxmin()]; b = g.loc[g.nm_jaluit.idxmin()]
        out["ships"].append(dict(deck=int(dk), id=i, n=int(len(g)), first=g.when.iloc[0], last=g.when.iloc[-1], closest_mili=dict(nm=int(a.nm_mili), when=a.when, lat=a.lat, lon=a.lon), closest_jaluit=dict(nm=int(b.nm_jaluit), when=b.when)))
    near = d[(d.nm_mili <= 300) & (((d.mo == 7) & (d.dy <= 20)))]; out["within_300nm_of_mili_1_to_20_july"] = near[["when", "lat", "lon", "deck", "id", "c1", "wind_from", "wind_ms", "slp", "nm_mili", "nm_jaluit"]].to_dict("records")
    out["track_437352"] = track("437352"); out["track_437221"] = track("437221"); out["track_JP015953"] = track("JP015953")
    json.dump(out, open(os.path.join(O, "marshalls.json"), "w"), indent=1)
    for i in ("437352", "437221", "JP015953"):
        t = out["track_" + i]; print("ship", i, len(t["reports"]), "reports;", "stops (no report for 30 h or more):"); [print("    ", s) for s in t["stops"]]
        if len(t["reports"]) < 40: print("    all reports:", [(r["gmt"][5:], r["lat"], r["lon"]) for r in t["reports"]])
    print(out["n_reports"], "reports"); [print("  deck", x) for x in out["by_deck"]]
    print("ships sorted by closest approach to Mili:"); [print("  ", s) for s in sorted(out["ships"], key=lambda s: s["closest_mili"]["nm"])[:25]]
    print("within 300 nm of Mili, 1-20 July:", len(near)); print(near[["when", "lat", "lon", "deck", "id", "c1", "nm_mili", "nm_jaluit"]].to_string(index=False)[:5000])

if __name__ == "__main__":
    main()
