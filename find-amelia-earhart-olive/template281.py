"""Was the form of the "281 north Howland" message already on the search's own radio net?

Navy Radio Wailupe copied, between 1130 and 1230 GMT on 5 July 1937:

    281 NORTH HOWLAND CALL KHAQQ BEYOND NORTH DONT HOLD WITH US MUCH LONGER
    ABOVE WATER SHUT OFF

calls281.py showed the Itasca keyed HOWLAND, NORTH and KHAQQ inside that hour.
This script asks about the opening, "<number> NORTH HOWLAND": had a position
for the aircraft been put in that form, on the same net, before?

It reads the official message files (Jacobson database, MSG8 and MSG9) and
the radio logs (RADREST), and lists

  1. every message before the reception that places something at
     "<number> [miles] <north...> [of] Howland",
  2. which two-word runs of the 281 text occur in any earlier message or
     logged transmission,
  3. the messages after the reception that repeat its form.

Writes out/template281.json.
"""
import json
import os
import re

from calls281 import logs
from jmsg import records

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
TEXT = "281 NORTH HOWLAND CALL KHAQQ BEYOND NORTH DONT HOLD WITH US MUCH LONGER ABOVE WATER SHUT OFF"
START, HEARD, REPORTED = "193707021900", "193707051130", "193707051312"

UNIT = r"(?:ONE|TWO|THREE|FOUR|FIVE|SIX|SEVEN|EIGHT|NINE|TEN|TWENTY|THIRTY|FORTY|FIFTY|SIXTY|SEVENTY|EIGHTY|NINETY|HUNDRED)"
NUM = r"(?:\d{2,3}|%s(?:[ -]?%s)*)" % (UNIT, UNIT)
NORTH = r"(?:NORTH ?NORTH ?WEST|NORTH ?WEST|NORTH ?EAST|NORTHWARD|NORTH|NNW|NNE|NW|NE)"
FORM = re.compile(r"\b(%s) (?:MILES? )?(?:DUE )?(%s)(?: WEST| EAST)? (?:OF |FROM )?HOWLAND" % (NUM, NORTH))


def messages():
    out, seen = [], set()
    for r in records("MSG8.PDF", "MSG9.PDF"):
        if (r["gmt"], r["text"][:50]) not in seen:
            seen.add((r["gmt"], r["text"][:50]))
            out.append(r)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    msgs = messages()
    before = [m for m in msgs if START <= m["gmt"] < HEARD]
    after = [m for m in msgs if REPORTED < m["gmt"] <= "193707092359"]

    def forms(ms):
        rows, seen = [], set()
        for m in ms:
            for f in FORM.finditer(m["text"]):
                key = (re.sub(r"\W", "", f.group(0))[:30], m["text"][:40])
                if key in seen:
                    continue
                seen.add(key)
                rows.append({"gmt": m["gmt"], "from": m["from"], "form": f.group(0),
                             "about_the_aircraft": bool(re.search(r"SOS|KHAQQ|EARHART|PLANE DOWN|AMATEUR", m["text"])),
                             "context": m["text"][max(0, f.start() - 170):f.end() + 90]})
        return rows

    # two-word runs of the 281 text in earlier traffic and in logged transmissions
    words = TEXT.split()
    runs = [" ".join(words[i:i + 2]) for i in range(len(words) - 1)]
    sent = [{"gmt": "193707%02d%s" % (r["day"], r["gmt"]), "from": "radio log " + r["source"],
             "text": r["literal"].upper()} for r in logs()]
    pool = sorted(before + [s for s in sent if START <= s["gmt"] < "193707051230"], key=lambda m: m["gmt"])
    found = {}
    for run in runs:
        rx = re.compile(r"\b" + run.replace(" ", r"\W+").replace("DONT", "DON.?T") + r"\b")
        hit = next((m for m in pool if rx.search(m["text"])), None)
        found[run] = {"earliest": hit["gmt"], "from": hit["from"], "count": sum(bool(rx.search(m["text"])) for m in pool)} if hit else None

    pre, post = forms(before), forms(after)
    res = {
        "text": TEXT, "copied_gmt": "1130-1230 5 July", "first_reported_gmt": REPORTED,
        "messages_read_before": len(before),
        "position_form_before": pre,
        "position_form_before_about_the_aircraft": [r for r in pre if r["about_the_aircraft"]],
        "two_word_runs": found,
        "runs_with_a_precedent": [k for k, v in found.items() if v],
        "runs_with_none": [k for k, v in found.items() if not v],
        "position_form_after": post,
    }
    json.dump(res, open(os.path.join(OUT, "template281.json"), "w"), indent=1)
    print("messages before the reception:", len(before))
    for r in pre:
        print("BEFORE", r["gmt"], r["from"], "|", r["form"], "| aircraft:", r["about_the_aircraft"], "|", r["context"][:230])
    for k, v in found.items():
        print("RUN", k, "|", v)
    for r in post:
        print("AFTER", r["gmt"], r["from"], "|", r["form"], "|", r["context"][:200])


if __name__ == "__main__":
    main()
