"""Which of the receptions rated credible say anything, and who heard those?

TIGHAR's catalog rates 57 post-loss receptions credible. Most are carriers,
dashes or voice too weak to read. A few carry words about where the aircraft
was or what state it was in, and those few carry the Gardner account's
picture of a plane on a reef with water rising.

This script sorts the credible receptions two ways and crosses them:

  who heard it   a station in the search (ships, island parties, Navy, Coast
                 Guard, Pan American, Nauru radio: trained operators on
                 Earhart's own frequencies), or a home listener (a member of
                 the public on a household short-wave set)
  what it held   nothing readable / a call sign or a word or two / scraps of
                 speech with no content reported / words about the aircraft's
                 place or state

The second sort is by hand, from the catalog's own "Content" field, and the
table of every word-bearing entry is written out so it can be checked. The
script also reads TIGHAR's own probability of reception for each entry, the
distance of each listener from Gardner, and the date of the earliest source
the catalog cites.

Reads the catalog pages fetched by catalog.py. Writes out/who_heard_words.json.
"""
import json
import math
import os
import re

from catalog import page

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
GARDNER = (-4.675, -174.518)
FIELDS = ["Z Time/Date", "Local Time/Date", "Gardner Time/Date", "Agency/Person", "Location", "Freq (kHz)",
          "Content", "Source", "Sources", "Probability", "Qual Factors", "Credibility"]

# Receptions whose content is more than a carrier, dashes or unreadable voice.
# kind: "state" = words about the aircraft's place or condition; "speech" = scraps of talk, no content
# reported; "call" = a call sign or a word or two.
# first_record: the earliest written source the catalog cites (year, note). where: listener's lat, lon.
WORDS = {
    "30607IA": ("call", "the word 'Earhart'", 1937, "radio log, same hour", None),
    "40650HD": ("call", "plane heard, no content given", 1937, "official message, a day later", None),
    "40720BR": ("call", "plane heard, 'details not given'", 1937, "official message", None),
    "41031PU": ("call", "a man's voice: '31'", 1937, "Pan American memo, 10 July", None),
    "50910BR": ("call", "KHAQQ to NRUI", 1937, "official message, same hour", None),
    "50916HD": ("call", "Earhart calling Itasca", 1937, "radio log, 30 minutes later", None),
    "51200ME": ("call", "signed off as 'Mrs. Putnam'", 1937, "Melbourne Argus, 10 July", (-37.81, 144.96)),
    "51417CV": ("call", "'NRUI' in Morse, then four dashes", 1937, "official message", None),
    "80718HD": ("call", "'talk of Earhart'", 1937, "radio log", None),
    "30800LE": ("state", "down on an uncharted island, part on land, part in water; navigator injured",
                1990, "letter to TIGHAR, 11 October 1990", (35.22, -101.83)),
    "31900PX": ("state", "down in ocean; on or near little island; water all around; very dark",
                1937, "Ashland Daily Independent, 9 July", (38.48, -82.64)),
    "41500RH": ("state", "ship is on a reef south of the equator (southeast of Howland in the Navy's record)",
                1937, "official message, eight hours later", (41.59, -109.20)),
    "41500CB": ("speech", "fragments of a man and a woman talking", 1937, "Toronto Daily Star, 5 July", (43.65, -79.38)),
    "51700CB": ("speech", "more fragments, same listener", 1937, "Toronto Daily Star, 6 July", (43.65, -79.38)),
    "61400CB": ("speech", "more fragments, same listener", 1937, "Toronto Daily Star, 6 July", (43.65, -79.38)),
    "50916CS": ("state", "still alive, better hurry, tell husband all right", 1937, "United Press, 5 July", (37.77, -122.42)),
    "51130WE": ("state", "281 north Howland call KHAQQ ... don't hold with us much longer above water shut off",
                1937, "official message, 40 minutes later", (21.28, -157.76)),
    "52130KK": ("state", "a notebook of phrases: water knee deep, names, numbers",
                1937, "a notebook kept at the time; made public in 2000; day of reception uncertain", (27.77, -82.64)),
    "71230LC": ("state", "taken in water, navigator badly hurt, can't hold on much longer",
                1991, "correspondence with TIGHAR, 1991", (45.19, -67.28)),
}
HOME = {"30800LE", "31900PX", "41500RH", "41500CB", "51700CB", "61400CB", "50916CS", "52130KK", "71230LC", "51200ME"}


def nm(p):
    a, b = math.radians(p[0]), math.radians(GARDNER[0])
    dl = math.radians(p[1] - GARDNER[1])
    h = math.sin((b - a) / 2) ** 2 + math.cos(a) * math.cos(b) * math.sin(dl / 2) ** 2
    return 2 * 3440.065 * math.asin(math.sqrt(h))


def entries():
    out = []
    for n in range(1, 6):
        for blk in re.split(r"\|\s*\d+\s+Identifier\s*\|", page(n))[1:]:
            parts = [x.strip() for x in blk.split("|")]
            e, i = {"Identifier": parts[0]}, 1
            while i < len(parts) - 1:
                if parts[i] in FIELDS and parts[i] not in e:
                    e[parts[i]] = parts[i + 1]
                    i += 2
                else:
                    i += 1
                if "Credibility" in e:
                    break
            out.append(e)
    return out


def prob(text):
    """TIGHAR's probability of reception: the largest plain decimal in the field (its best case)."""
    v = [float(x) for x in re.findall(r"(?<![\d.])0?\.\d+", text or "")]
    return max(v) if v else None


def fisher(a, b, c, d):
    """One-sided Fisher exact p for a 2x2 table [[a, b], [c, d]]: chance of a or more in the first cell."""
    def comb(n, k):
        return math.comb(n, k)
    n, r1, c1 = a + b + c + d, a + b, a + c
    return sum(comb(c1, x) * comb(n - c1, r1 - x) for x in range(a, min(r1, c1) + 1)) / comb(n, r1)


def main():
    os.makedirs(OUT, exist_ok=True)
    cred = [e for e in entries() if e.get("Credibility", "").strip(". ").lower().startswith("credible")]
    rows = []
    for e in cred:
        k = e["Identifier"]
        kind, said, year, record, where = WORDS.get(k, ("none", "", 1937, "", None))
        rows.append({"id": k, "who": e.get("Agency/Person", "")[:50], "where": e.get("Location", "")[:40],
                     "listener": "home" if k in HOME else "search station", "content": kind, "said": said,
                     "tighar_probability": prob(e.get("Probability")), "first_record_year": year,
                     "first_record": record, "nm_from_gardner": round(nm(where)) if where else None})
    missing = sorted(set(WORDS) - {r["id"] for r in rows})
    tab = {a: {b: sum(r["listener"] == a and r["content"] == b for r in rows) for b in ("none", "call", "speech", "state")}
           for a in ("search station", "home")}
    st = [r for r in rows if r["content"] == "state"]
    hs = [r for r in st if r["listener"] == "home"]
    res = {
        "credible_receptions": len(rows), "ids_in_table_not_found_credible": missing,
        "listener_by_content": tab,
        "state_words_at_search_stations": [r["id"] for r in st if r["listener"] != "home"],
        "state_words_at_home": [r["id"] for r in hs],
        "home_listeners_with_state_words": len({r["who"] for r in hs}),
        "fisher_p_state_words_go_with_home_listeners": fisher(
            tab["home"]["state"], sum(tab["home"].values()) - tab["home"]["state"],
            tab["search station"]["state"], sum(tab["search station"].values()) - tab["search station"]["state"]),
        "home_state_nm_from_gardner_min_max": [min(r["nm_from_gardner"] for r in hs), max(r["nm_from_gardner"] for r in hs)],
        "home_state_tighar_probability_min_max": [min(r["tighar_probability"] for r in hs if r["tighar_probability"] is not None),
                                                  max(r["tighar_probability"] for r in hs if r["tighar_probability"] is not None)],
        "search_station_tighar_probability_median": sorted(
            r["tighar_probability"] for r in rows if r["listener"] != "home" and r["tighar_probability"] is not None)[
            len([r for r in rows if r["listener"] != "home" and r["tighar_probability"] is not None]) // 2],
        "state_words_first_written_after_1937": [r["id"] for r in st if r["first_record_year"] > 1937],
        "word_bearing_entries": [r for r in rows if r["content"] != "none"],
    }
    json.dump(res, open(os.path.join(OUT, "who_heard_words.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "word_bearing_entries"}, indent=1))
    for r in res["word_bearing_entries"]:
        print(r["id"], "|", r["listener"], "|", r["content"], "|", r["tighar_probability"], "|", r["nm_from_gardner"],
              "|", r["first_record"], "|", r["said"][:70])


if __name__ == "__main__":
    main()
