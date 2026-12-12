"""Witness screen: which ships and buoys reported weather near the 7th arc around 00:19 UTC on 8 March 2014?

Source: ICOADS Release 3.1 monthly file for March 2014 (NOAA NCEI, public; IMMA1 fixed-width format),
https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/IMMA1_R3.1.0_2014-03.gz
Output: results/witness.json
"""
import gzip
import json
from pathlib import Path

import numpy as np

import paths
import sat

HERE = Path(__file__).resolve().parent
F = HERE / "data" / "icoads" / "IMMA1_R3.1.0_2014-03.gz"
PT = {"0": "navy ship", "1": "merchant ship", "2": "ocean station vessel", "3": "ocean station vessel off station",
      "4": "lightship", "5": "ship", "6": "moored buoy", "7": "drifting buoy", "8": "ice buoy", "9": "ice station",
      "10": "oceanographic station", "11": "MBT", "12": "XBT", "13": "coastal-marine automated station",
      "14": "other coastal station", "15": "oil platform", "16": "tide gauge", "17": "CTD", "18": "profiling float",
      "19": "undulating instrument", "20": "autonomous pinniped", "21": "glider"}


def num(s, scale=1.0):
    s = s.strip()
    return float(s) * scale if s else None


def main():
    t7 = sat.hms("00:19:29.416")
    arc_lat = np.arange(-45.0, -5.0, 0.05)
    arc_lon = paths.arc_lon_v(t7, 18400.0, arc_lat, 0.0)
    rows, n_all = [], 0
    with gzip.open(F, "rt", encoding="latin-1") as f:
        for line in f:
            if line[:4] != "2014" or line[4:6].strip() != "3" or line[6:8].strip() not in ("7", "8"):
                continue
            day, hr = int(line[6:8]), num(line[8:12], 0.01)
            lat, lon = num(line[12:17], 0.01), num(line[17:23], 0.01)
            if hr is None or lat is None or lon is None:
                continue
            if lon < 0:
                lon += 360.0
            t = (day - 7) * 86400 + hr * 3600.0           # seconds after 2014-03-07 00:00 UTC
            if not (-46 <= lat <= -5 and 78 <= lon <= 115 and 12 * 3600 <= t <= 36 * 3600):
                continue
            n_all += 1
            pt = line[124:126].strip() if len(line) > 126 else ""
            d = np.degrees(np.arccos(np.clip(np.sin(np.radians(lat)) * np.sin(np.radians(arc_lat)) + np.cos(np.radians(lat))
                                             * np.cos(np.radians(arc_lat)) * np.cos(np.radians(arc_lon - lon)), -1, 1))) * 111.195
            i = int(np.argmin(d))
            rows.append({"t_utc_h": round(t / 3600.0 - 24.0, 2), "lat": lat, "lon": lon, "id": line[34:43].strip(),
                         "platform": PT.get(pt, pt or "?"), "km_from_arc": float(d[i]), "arc_lat": float(arc_lat[i]),
                         "wind_kt_or_ms": num(line[50:53], 0.1), "vis_code": line[54:56].strip(), "weather_code": line[56:58].strip(),
                         "cloud_total_oktas": line[79:80].strip() if len(line) > 80 else ""})
    kinds = {}
    for r in rows:
        kinds[r["platform"]] = kinds.get(r["platform"], 0) + 1
    ships = [r for r in rows if "ship" in r["platform"] or r["platform"] == "?"]
    near = sorted([r for r in ships if abs(r["t_utc_h"]) <= 6.5], key=lambda r: r["km_from_arc"])
    print(f"{n_all} reports in 46S-5S, 78E-115E between 7 March 12:00 and 8 March 12:00 UTC:", kinds)
    print("ship reports within 6.5 h of 00:19 UTC, nearest to the 7th arc first:")
    for r in near[:14]:
        print(f"  {r['t_utc_h']:+6.2f} h  {r['lat']:7.2f} {r['lon']:7.2f}  {r['km_from_arc']:6.0f} km from arc (at {r['arc_lat']:.1f})  id {r['id'] or '-':<9} {r['platform']}")
    south = [r for r in near if r["arc_lat"] <= -25]
    print(f"ships within 300 km of the arc south of 25S in that window: {sum(1 for r in south if r['km_from_arc'] <= 300)}")
    buoys = sorted([r for r in rows if "buoy" in r["platform"] and abs(r["t_utc_h"]) <= 1.0 and r["arc_lat"] <= -20], key=lambda r: r["km_from_arc"])
    seen, uniq = set(), []
    for r in buoys:
        if r["id"] not in seen:
            seen.add(r["id"])
            uniq.append(r)
    print("drifting/moored buoys within 1 h, nearest to the arc south of 20S:")
    for r in uniq[:8]:
        print(f"  {r['lat']:7.2f} {r['lon']:7.2f}  {r['km_from_arc']:6.0f} km (arc {r['arc_lat']:.1f})  id {r['id']} {r['platform']}")
    (HERE / "results" / "witness.json").write_text(json.dumps({"counts": kinds, "ships_nearest": near[:40], "buoys_nearest": uniq[:20]}, indent=1))


if __name__ == "__main__":
    main()
