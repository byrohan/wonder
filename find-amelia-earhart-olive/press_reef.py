"""Was "on a reef, south of the equator" in circulation before it was heard?

One reception rated credible gives a place in words that fit Gardner: at
about 1500 GMT on 4 July 1937 (8 a.m. Mountain time, a Sunday) Dana Randolph
of Rock Springs, Wyoming, reported a woman saying "This is Amelia Earhart.
Ship is on a reef south of the equator." A message heard after its content
was public is weaker evidence than one heard before.

Two records are read here, both dated:

1. The official messages of 2 to 4 July (MSG8.PDF, Jacobson database on
   tighar.org), for the first time a place south of the equator, or land,
   was put on the wire.
2. US newspapers of 2 to 5 July 1937 in the Library of Congress
   "Chronicling America" collection (full page text, machine-read), for
   reef, coral, sand spit, equator, south latitude and Phoenix in the
   Earhart stories.

The newspaper collection is thin for 1937 (a few dozen pages mention
Earhart in these days), so a miss would mean little; a hit is a hit.

Writes out/press_reef.json.
"""
import json
import os
import re
import time
import urllib.parse

import pymupdf
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "out")
UA = {"User-Agent": "research-script/1.0"}
SEARCH = "https://www.loc.gov/collections/chronicling-america/"
TEXTS = "https://tile.loc.gov/text-services/word-coordinates-service"
MSG8 = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF"
HEARD = "193707041500"          # Randolph, about 1500 to 1525 GMT 4 July
TERMS = {"reef": r"\breefs?\b", "coral": r"\bcoral\b", "sand spit": r"\bsand[- ]?(spit|split|bar|bank)s?\b",
         "equator": r"\bequator\b", "south latitude": r"\bsouth lat|\bdegrees? (\d+ minutes? )?south\b",
         "Phoenix": r"\bph(oe|e|œ)nix\b", "on land": r"\bon land\b", "atoll": r"\batolls?\b",
         "south of Howland": r"\bsouth(east|west)? of how ?land",
         "signals heard": r"(signals?|s ?o ?s|distress calls?|voice)\W.{0,80}(heard|picked up|intercepted)"}
# the same-day official record of the Wyoming reception, and its relays
RELAY = r"ROCK ?SPRINGS"
STORY = r"(?i)earhart|putnam|noonan|amelia|itasca|howland|aviatrix"


def get(url, params, tries=3):
    for k in range(tries):
        r = requests.get(url, params=params, headers=UA, timeout=120)
        if r.status_code == 200:
            return r
        time.sleep(10 * (k + 1))
    r.raise_for_status()


def pages():
    """Every page of 2 to 5 July 1937 whose text holds 'earhart'."""
    d = os.path.join(DATA, "press")
    os.makedirs(d, exist_ok=True)
    idx = os.path.join(d, "index.json")
    if os.path.exists(idx):
        return json.load(open(idx))
    out, sp = [], 1
    while True:
        j = get(SEARCH, {"dl": "page", "start_date": "1937-07-02", "end_date": "1937-07-05", "qs": "earhart",
                         "ops": "AND", "searchType": "advanced", "fo": "json", "c": 100, "sp": sp}).json()
        for r in j.get("results", []):
            seg = urllib.parse.parse_qs(urllib.parse.urlparse(r["word_coordinates_url"]).query)["segment"][0]
            out.append({"date": r["date"], "title": re.sub(r"^Image \d+ of ", "", r["title"]),
                        "page": r["id"].split("sp=")[-1], "url": r["id"].replace("http://", "https://"), "segment": seg})
        if sp >= (j.get("pagination", {}).get("total") or 1):
            break
        sp += 1
        time.sleep(4)
    json.dump(out, open(idx, "w"), indent=1)
    return out


def text(p):
    f = os.path.join(DATA, "press", re.sub(r"\W+", "_", p["segment"])[-90:] + ".txt")
    if os.path.exists(f):
        return open(f).read()
    j = get(TEXTS, {"segment": p["segment"], "format": "alto_xml", "full_text": "1"}).json()
    t = " ".join((v.get("full_text") or "") for v in j.values() if isinstance(v, dict))
    open(f, "w").write(t)
    time.sleep(3)                      # one page every few seconds
    return t


def official():
    """Official messages before the reception that put the aircraft on land or south of the equator."""
    d = os.path.join(DATA, "jacobson")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "MSG8.PDF")
    if not os.path.exists(p):
        open(p, "wb").write(get(MSG8, None).content)
    t = re.sub(r"\s+", " ", "\n".join(pg.get_text() for pg in pymupdf.open(p)))
    seen, out = set(), []
    for txt, z, who in sorted(re.findall(r"Text: (.*?)_{5,}\s*Dztzf (\d{12})(\w*)", t), key=lambda a: a[1]):
        if not ("193707021900" <= z < HEARD) or txt[:60] in seen:
            continue
        hit = [k for k, rx in TERMS.items() if re.search(rx, txt, re.I)]
        if hit and re.search(r"EARHART|PLANE", txt):
            seen.add(txt[:60])
            out.append({"gmt": z, "from": who, "terms": hit, "text": txt[:330]})
    return out


def relay():
    """How the official messages recorded the Wyoming reception, in time order."""
    t = re.sub(r"\s+", " ", "\n".join(pg.get_text() for pg in pymupdf.open(os.path.join(DATA, "jacobson", "MSG8.PDF"))))
    out = [{"gmt": z, "from": who, "text": txt[:260]} for txt, z, who in
           sorted(re.findall(r"Text: (.*?)_{5,}\s*Dztzf (\d{12})(\w*)", t), key=lambda a: a[1]) if re.search(RELAY, txt)]
    return out[:2]


def main():
    os.makedirs(OUT, exist_ok=True)
    pg = pages()
    hits = []
    for p in pg:
        t = re.sub(r"\s+", " ", text(p))
        for name, rx in TERMS.items():
            for m in re.finditer(rx, t, re.I):
                ctx = t[max(0, m.start() - 500):m.start() + 500]
                if not re.search(STORY, ctx):
                    continue
                if name == "equator" and re.search(r"(?i)(circle|girdl|around|round|about|at|along) (the )?(globe|world|earth)?.{0,25}equator", ctx[380:560]):
                    continue                     # "round the world at the equator": the flight, not the place
                hits.append({"date": p["date"], "paper": p["title"], "page": p["page"], "url": p["url"], "term": name,
                             "words": t[max(0, m.start() - 110):m.start() + 110].strip()})
    # one line per paper, page and term
    seen, rows = set(), []
    for h in sorted(hits, key=lambda h: (h["date"], h["paper"], h["page"])):
        k = (h["date"], h["paper"], h["page"], h["term"])
        if k not in seen:
            seen.add(k)
            rows.append(h)
    by_day = {}
    for d in ("1937-07-02", "1937-07-03", "1937-07-04", "1937-07-05"):
        n = [p for p in pg if p["date"] == d]
        by_day[d] = {"pages_with_earhart": len(n), "papers": len({p["title"] for p in n}),
                     "terms_found": sorted({h["term"] for h in rows if h["date"] == d})}
    res = {"reception_gmt": HEARD, "pages_read": len(pg), "by_day": by_day, "press_hits": rows,
           "official_messages_before_reception": official(), "first_official_record_of_the_reception": relay()}
    json.dump(res, open(os.path.join(OUT, "press_reef.json"), "w"), indent=1)
    print(json.dumps(by_day, indent=1))
    for h in rows:
        print(h["date"], "|", h["paper"][:48], "p." + h["page"], "|", h["term"], "|", h["words"])
    for o in res["first_official_record_of_the_reception"] + res["official_messages_before_reception"]:
        print(o["gmt"], o["from"], o.get("terms", ""), "|", o["text"][:230])


if __name__ == "__main__":
    main()
