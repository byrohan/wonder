"""Was the "281 north" message an echo of the searchers' own traffic?

Section 21 found that receptions rated credible tend to follow the searchers'
transmissions. The 281 message was copied at Navy Radio Wailupe at 1130-1230
GMT on 5 July 1937 as broken Morse:

  281 NORTH HOWLAND CALL KHAQQ BEYOND NORTH DONT HOLD WITH US MUCH LONGER
  ABOVE WATER SHUT OFF

If operators were copying scraps of official traffic about the search, the
words should be there in messages sent before 1130 GMT. This looks for them
in the Jacobson database of 1937 messages (files MSG8 and MSG9 on tighar.org,
1 to 8 July): every message dated before the reception is searched for each
word or phrase of the 281 text.

Writes out/echo281.json.
"""
import json
import os
import re

import pymupdf
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "jacobson")
OUT = os.path.join(HERE, "out")
BASE = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/"
START, HEARD = "193707020000", "193707051130"
TOKENS = ["281", "NORTH", "HOWLAND", "CALL", "KHAQQ", "BEYOND", "HOLD", "WITH US",
          "MUCH LONGER", "LONGER", "ABOVE WATER", "WATER", "SHUT OFF", "SHUT"]
# words that carry the message; NORTH, HOWLAND, CALL and KHAQQ are in any search traffic
DISTINCT = ["281", "BEYOND", "HOLD", "WITH US", "MUCH LONGER", "ABOVE WATER", "SHUT OFF"]


def text(name):
    os.makedirs(DATA, exist_ok=True)
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        r = requests.get(BASE + name, headers={"User-Agent": "research-script/1.0"}, timeout=120)
        r.raise_for_status()
        with open(p, "wb") as f:
            f.write(r.content)
    return re.sub(r"\s+", " ", "\n".join(pg.get_text() for pg in pymupdf.open(p)))


def records():
    seen, out = set(), []
    for name in ("MSG8.PDF", "MSG9.PDF"):
        for m in re.finditer(r"Text: (.*?)_{5,}\s*Dztzf (\d{12})(\w*)", text(name)):
            body, stamp, src = m.group(1).strip(), m.group(2), m.group(3)
            key = (stamp, body[:80])
            if key not in seen:
                seen.add(key)
                out.append({"gmt": stamp, "from": src, "text": body})
    return sorted(out, key=lambda r: r["gmt"])


def has(tok, s):
    return re.search(r"\b" + re.escape(tok) + r"\b", s) is not None


def main():
    os.makedirs(OUT, exist_ok=True)
    recs = records()
    before = [r for r in recs if START <= r["gmt"] < HEARD]
    after = [r for r in recs if r["gmt"] >= HEARD]
    counts = {t: sum(has(t, r["text"]) for r in before) for t in TOKENS}
    best = sorted(before, key=lambda r: -sum(has(t, r["text"]) for t in DISTINCT))[:5]
    res = {
        "messages_parsed": len(recs),
        "messages_2_july_to_reception": len(before),
        "messages_after": len(after),
        "messages_before_containing": counts,
        "distinct_words": DISTINCT,
        "most_distinct_words_in_one_earlier_message": max(
            sum(has(t, r["text"]) for t in DISTINCT) for r in before),
        "closest_earlier_messages": [
            {"gmt": r["gmt"], "from": r["from"],
             "distinct_words": [t for t in DISTINCT if has(t, r["text"])],
             "text": r["text"][:240]} for r in best],
        "first_281_in_traffic": next((r["gmt"] for r in recs if has("281", r["text"])), None),
        "messages_with_281_after": sum(has("281", r["text"]) for r in after),
    }
    with open(os.path.join(OUT, "echo281.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("messages parsed:", len(recs), " from 2 July to 1130 GMT 5 July:", len(before))
    for t in TOKENS:
        print("   %-12s in %3d earlier messages" % (t, counts[t]))
    print("most distinct words in any one earlier message:",
          res["most_distinct_words_in_one_earlier_message"], "of", len(DISTINCT))
    for r in res["closest_earlier_messages"]:
        print("  ", r["gmt"], r["from"], r["distinct_words"], "|", r["text"][:150])
    print("first 281 in the traffic:", res["first_281_in_traffic"],
          " messages with 281 afterwards:", res["messages_with_281_after"])


if __name__ == "__main__":
    main()
