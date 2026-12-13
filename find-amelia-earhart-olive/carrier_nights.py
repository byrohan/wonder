"""The carrier under the Howland bearing, night by night.

TIGHAR's catalog rates one radio bearing far above the rest: Howland Island,
1105 GMT on 5 July 1937, a weak unmodulated carrier slightly above 3105 kHz,
read as south-south-east or north-north-west (catalog 51105HD, credible,
reception probability 0.78). Section 43 showed the carrier lasted two to three
hours that night.

This script asks three things of the records:

  1. Was a long carrier on or near 3105 kHz logged at the same hours on the
     other nights of the week?  (radio logs, Jacobson database)
  2. How does the catalog rate those other nights, and on what ground?
  3. What did the operators on Howland call it?
  4. Howland kept the watch on 3105 until 14 July. On how many nights did it
     log an unidentified signal there, and how many of those nights fall after
     the last reception the catalog accepts?

Reads the radio logs (calls281.logs) and the catalog pages (catalog.page).
Writes out/carrier_nights.json.
"""
import json
import math
import os
import re

from calls281 import logs
from who_heard_words import entries

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
HOWLAND = (0.807, -176.617)
BEARING = (5, "1105")                     # day of July, GMT
PLACES = {"Gardner": (-4.675, -174.518), "Baker": (0.195, -176.479), "Tutuila, Samoa": (-14.28, -170.70),
          "Midway": (28.21, -177.37), "Tokyo": (35.68, 139.77), "Osaka": (34.69, 135.50),
          "Taipei": (25.04, 121.56), "Saipan": (15.19, 145.75), "Jaluit": (5.92, 169.64),
          "Managua, Nicaragua": (12.13, -86.25)}
LONG = r"CONTINUOUS|CONSTANTLY|STILL (HEAR|CARRIER)|CARRIER STILL|SAME CARRIER|LAST COUPLE OF HOURS|OVER TWO HOURS|STILL ON"
NAMED = r"JAP|BROADCAST|FOREIGN|RUSSIA"


def bearing(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (a[0], a[1], b[0], b[1]))
    y = math.sin(lo2 - lo1) * math.cos(la2)
    x = math.cos(la1) * math.sin(la2) - math.sin(la1) * math.cos(la2) * math.cos(lo2 - lo1)
    return math.degrees(math.atan2(y, x)) % 360


VARIATION = 9.5                           # degrees east at Howland in 1937, as in stations.py


def off(b):
    """Degrees from the nearer of the two compass points logged: SSE or NNW magnetic, 167 or 347 true."""
    return min(abs((b - c - VARIATION + 180) % 360 - 180) for c in (157.5, 337.5))


def minutes(day, hhmm):
    return day * 1440 + int(hhmm[:2]) * 60 + int(hhmm[2:])


def main():
    os.makedirs(OUT, exist_ok=True)
    L = sorted(logs(), key=lambda r: (r["day"], r["gmt"]))
    night = [r for r in L if 3 <= r["day"] <= 9 and "0800" <= r["gmt"] <= "1400"
             and (r["khz"] is None or 3095 <= r["khz"] <= 3115)]

    # 1. long carriers, night by night
    nights = {}
    for r in night:
        t = r["literal"].upper()
        if "CARRIER" in t and re.search(LONG, t):
            n = nights.setdefault(r["day"], {"first": r["gmt"], "last": r["end"] or r["gmt"], "entries": []})
            n["last"] = max(n["last"], r["end"] or r["gmt"])
            n["entries"].append({"gmt": r["gmt"], "to": r["end"], "by": r["source"], "record": r["record"], "log": r["literal"][:200]})

    # 3. what the operators called it
    named = [{"day": r["day"], "gmt": r["gmt"], "by": r["source"], "record": r["record"], "log": r["literal"][:220],
              "hours_after_the_bearing": round((minutes(r["day"], r["gmt"]) - minutes(*BEARING)) / 60, 1)}
             for r in L if 3 <= r["day"] <= 9 and re.search(NAMED, r["literal"].upper())
             and re.search(r"3105|310\d|CARRIER|HARMONIC", r["literal"].upper())]

    # the Howland watch on the night of the bearing, in its own words
    watch = [{"gmt": r["gmt"], "khz": r["khz"], "record": r["record"], "log": r["literal"][:230],
              "hours_after_the_bearing": round((minutes(r["day"], r["gmt"]) - minutes(*BEARING)) / 60, 1)}
             for r in L if r["source"] == "HOWLAND" and r["day"] == 5 and "1030" <= r["gmt"] <= "1610"
             and re.search(r"CARRIER|MUSIC|JAP|BEARING|RELIEVED|WATCH", r["literal"].upper())]

    # 4. Howland's whole watch, 5 to 13 July: unidentified signals on 3105, night by night
    SIG = r"CARRIER|FONE|MUSIC|JAP|CW|DASHES|RADIOFONE|SIGS"
    OWN = r"NRUI|ITASCA|K6INF|WORKING|SKED|WATCH|CONTACTED|BATTER"
    how_nights = {}
    for r in L:
        t = r["literal"].upper()
        if r["source"] != "HOWLAND" or not re.search(SIG, t) or (re.search(OWN, t) and "JAP" not in t) or t.startswith("NO SIGS"):
            continue
        n = how_nights.setdefault(r["day"], {"signals": 0, "named_japanese": 0, "hours": []})
        n["signals"] += 1
        n["named_japanese"] += bool(re.search(r"JAP", t))
        n["hours"].append(r["gmt"])
        n.setdefault("log", []).append("%s %s" % (r["gmt"], r["literal"][:110]))

    # 2. the catalog on long carriers
    cat = entries()
    rule = [{"id": e["Identifier"], "when": e.get("Z Time/Date", ""), "rating": e.get("Credibility", "").strip(". "),
             "probability": (e.get("Probability") or "")[:12], "ground": e.get("Qual Factors", "")[:230]}
            for e in cat if re.search(r"not plausible for Earhart to (have|key)", e.get("Qual Factors", ""))]
    hd = next(e for e in cat if e["Identifier"] == "51105HD")
    how = [{"id": e["Identifier"], "when": e.get("Z Time/Date", ""), "rating": e.get("Credibility", "").strip(". "),
            "content": e.get("Content", "")[:160]} for e in cat
           if e["Identifier"].endswith("HD") and e["Identifier"][0] in "6789"]
    # last reception the catalog rates credible, any station
    cred = sorted(e["Identifier"] for e in cat if e.get("Credibility", "").strip(". ").lower() == "credible"
                  and re.match(r"\d{5}", e["Identifier"]))
    last = cred[-1]
    last_day, last_hhmm = int(last[0]), last[1:5]
    after = {d: n for d, n in how_nights.items() if d > last_day or (d == last_day and max(n["hours"]) > last_hhmm)}
    for d, n in how_nights.items():
        n["catalog_entries"] = [e["Identifier"] + " " + e.get("Credibility", "").strip(". ") for e in cat
                                if e["Identifier"].endswith("HD") and e["Identifier"][0] == str(d)] if d < 10 else []

    res = {
        "bearing": {"id": "51105HD", "gmt": "5 July 1105", "rating": hd.get("Credibility", "").strip(". "),
                    "probability": hd.get("Probability", "")[:8], "content": hd.get("Content", "")[:330],
                    "ground": hd.get("Qual Factors", "")[:620]},
        "long_carrier_by_night": nights,
        "nights_with_a_long_carrier": sorted(nights),
        "catalog_entries_rejected_for_being_long": rule,
        "rejected_for_being_long_and_not_credible": sum(r["rating"].lower().startswith("not") for r in rule),
        "howland_watch_on_the_night_of_the_bearing": watch,
        "what_operators_called_it": named,
        "catalog_entries_naming_a_japanese_station_on_3105": [
            e["Identifier"] for e in cat if e["Identifier"].endswith("HD") and re.search(r"(?i)japan", " ".join(map(str, e.values())))],
        "catalog_entries_for_howland_6_to_9_july": how,
        "howland_watch_by_night": how_nights,
        "nights_of_watch_with_an_unidentified_signal_on_3105": len(how_nights),
        "howland_signals_logged": sum(n["signals"] for n in how_nights.values()),
        "howland_signals_named_japanese": sum(n["named_japanese"] for n in how_nights.values()),
        "howland_signals_after_last_credible": sum(sum(h > last_hhmm or d > last_day for h in n["hours"]) for d, n in how_nights.items() if d >= last_day),
        "howland_catalog_entries_from_the_bearing_on": [e["Identifier"] + " " + e.get("Credibility", "").strip(". ") for e in cat
                                                        if e["Identifier"].endswith("HD") and e["Identifier"] >= "51105"],
        "nights_named_japanese": sorted(d for d, n in how_nights.items() if n["named_japanese"]),
        "last_credible_reception_in_catalog": last,
        "nights_with_a_signal_after_it": sorted(after),
        "bearing_from_midway": {k: round(bearing(PLACES["Midway"], v), 1) for k, v in PLACES.items() if k != "Midway"},
        "bearing_from_howland": {k: {"degrees": round(bearing(HOWLAND, v), 1), "off_SSE_or_NNW_magnetic": round(off(bearing(HOWLAND, v)), 1)}
                                 for k, v in PLACES.items()},
    }
    json.dump(res, open(os.path.join(OUT, "carrier_nights.json"), "w"), indent=1)
    print("bearing entry:", res["bearing"]["rating"], res["bearing"]["probability"])
    for d, n in nights.items():
        print("night of %d July: long carrier logged %s to %s GMT, %d entries, by %s" % (
            d, n["first"], n["last"], len(n["entries"]), sorted({e["by"] for e in n["entries"]})))
    print("catalog entries with the 'not plausible to key continuously' ground:")
    for r in rule:
        print("  ", r["id"], r["when"], "|", r["rating"], "|", r["probability"])
    print("Howland, the night of the bearing:")
    for r in watch:
        print("  ", r["gmt"], "(%+.1f h)" % r["hours_after_the_bearing"], "|", r["log"][:150])
    print("catalog entries from Howland that name a Japanese station:", res["catalog_entries_naming_a_japanese_station_on_3105"])
    print("what the operators called it:")
    for r in named:
        print("  ", r["day"], r["gmt"], r["by"], "(%+.1f h)" % r["hours_after_the_bearing"], "|", r["log"][:150])
    print("Howland's watch on 3105, unidentified signals by night (July):")
    for d, n in sorted(how_nights.items()):
        print("  ", d, "signals", n["signals"], "named Japanese", n["named_japanese"], "hours", n["hours"][0], "-", n["hours"][-1],
              "| catalog:", ", ".join(n["catalog_entries"]) or "none")
    print("Howland entries:", res["howland_signals_logged"], "| named Japanese:", res["howland_signals_named_japanese"],
          "| after the last credible reception:", res["howland_signals_after_last_credible"],
          "| in the catalog:", res["howland_catalog_entries_from_the_bearing_on"])
    print("last reception rated credible in the catalog:", last, "| nights with a signal at Howland after it:", sorted(after))
    print("from Midway:", res["bearing_from_midway"])
    print("catalog, Howland 6-9 July:")
    for r in how:
        print("  ", r["id"], r["when"], "|", r["rating"], "|", r["content"][:110])
    for k, v in res["bearing_from_howland"].items():
        print("  from Howland to", k, v)


if __name__ == "__main__":
    main()
