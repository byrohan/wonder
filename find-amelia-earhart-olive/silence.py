#!/usr/bin/env python3
"""The silence after 2013 GMT: what the Itasca was listening to, and how often the aircraft had been calling.

At 2013 GMT on 2 July the aircraft said it was on the line 157-337 and would repeat the message on 6210 kHz.
Nothing more was heard. How much that says depends on two things this script reads from the Itasca's own
radio logs for that day (RAD0702.PDF in Jacobson's database: both radio positions and the Howland party):

1. Was the ship listening, and on which frequencies?  Every entry after 2013 that records listening or
   hearing nothing is counted, by frequency named.
2. How regular had the aircraft's calls been?  Its schedule was a quarter past and a quarter to the hour.
   From 1745 (the first call inside ground-wave range) each slot is marked heard or not.

From the second comes the chance of a call in each later slot (rule of succession), and from that the chance
of the silence if the aircraft was still flying within range at each slot. where.py uses the same numbers.
Writes out/silence.json.
"""
import json
import os
import re

import pymupdf
import requests

H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "data", "rad0702")
O = os.path.join(H, "out")
URL = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOLOG/RAD0702.PDF"
HEARD = re.compile(r"^(KHAQQ CLNG|KHAQQ TO ITASCA|WANTS BEARING|ABOUT TWO HUNDRED|PSE TAKE BEARING|I WILL MAKE)")
NIGHT = re.compile(r"HEARD EARHART|EARHART HEARD|ABLE HEAR EARHART|HRD EARHART PLANE|EARHART BROKE IN")
LISTEN = re.compile(r"LSN|LISTENING|TUNING|\bNIL\b|\bNI FROM|NOTHING|NO SIGS|UNH")
LISTEN_SLOTS = 0.9          # chance the ship would log a call made in a slot, given the watch below


def records():
    p = os.path.join(D, "RAD0702.PDF")
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True)
        r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=120)
        r.raise_for_status()
        open(p, "wb").write(r.content)
    text = "\n".join(pg.get_text() for pg in pymupdf.open(p))
    out = []
    for b in re.split(r"_{60,}", text):
        m = re.search(r"DATEZ:\s*(\d\d)/(\d\d)/\d\d\s+TIMEBZ:\s*(\d{4})", b)
        s = re.search(r"SOURCE:\s*(\S+)", b)
        lit = re.search(r"LITERAL:(.*?)(?:TRANSLATION:|SOURCE:)", b, re.S)
        if m and s and lit:
            out.append(dict(day=int(m.group(2)), gmt=m.group(3), source=s.group(1), literal=" ".join(lit.group(1).split())))
    return out


def mins(hhmm):
    return int(hhmm[:2]) * 60 + int(hhmm[2:])


def main():
    R = [r for r in records() if r["day"] == 2]
    heard = [r for r in R if r["source"] == "BELLARTS" and "1700" <= r["gmt"] <= "2100" and HEARD.search(r["literal"])]
    times = sorted({r["gmt"] for r in heard})
    print("calls from the aircraft logged at position 2, 1700 to 2100 GMT:", times)
    slots = []
    for h in (17, 18, 19, 20):
        for mm in (15, 45):
            t = h * 60 + mm
            if 17 * 60 + 45 <= t <= 20 * 60 + 15:
                hit = [x for x in times if abs(mins(x) - t) <= 5]
                slots.append(dict(slot="%02d%02d" % (h, mm), heard=bool(hit), logged_at=hit))
    for s in slots:
        print("  slot %s  %s %s" % (s["slot"], "heard" if s["heard"] else "not heard", s["logged_at"]))
    k15 = sum(s["heard"] for s in slots if s["slot"].endswith("15"))
    n15 = sum(1 for s in slots if s["slot"].endswith("15"))
    k45 = sum(s["heard"] for s in slots if s["slot"].endswith("45"))
    n45 = sum(1 for s in slots if s["slot"].endswith("45"))
    p15, p45 = (k15 + 1) / (n15 + 2), (k45 + 1) / (n45 + 2)
    print("quarter past: %d of %d heard -> %.2f | quarter to: %d of %d heard -> %.2f (rule of succession)" % (k15, n15, p15, k45, n45, p45))

    # the whole night, from the first call heard (1415): before 1745 a missed slot may be propagation, not a missed call
    heard_n = sorted({r["gmt"] for r in R if r["source"] in ("BELLARTS", "ITASCA1") and "1400" <= r["gmt"] <= "2100"
                      and (HEARD.search(r["literal"]) or NIGHT.search(r["literal"]))})
    night = []
    for h in range(14, 21):
        for mm in (15, 45):
            t = h * 60 + mm
            if t <= 20 * 60 + 15:
                hit = [x for x in heard_n if -5 <= mins(x) - t <= 12]
                night.append(dict(slot="%02d%02d" % (h, mm), heard=bool(hit), logged_at=hit))
    a15 = [s_["heard"] for s_ in night if s_["slot"].endswith("15")]
    a45 = [s_["heard"] for s_ in night if s_["slot"].endswith("45")]
    q15, q45 = (sum(a15) + 1) / (len(a15) + 2), (sum(a45) + 1) / (len(a45) + 2)
    print("\nwhole night from 1415: " + "  ".join("%s%s" % (s_["slot"], "+" if s_["heard"] else "-") for s_ in night))
    print("quarter past: %d of %d heard -> %.2f | quarter to: %d of %d heard -> %.2f" % (sum(a15), len(a15), q15, sum(a45), len(a45), q45))
    surv_n, rows_n = 1.0, []
    for hh, mm in ((20, 45), (21, 15), (21, 45), (22, 15), (22, 45), (23, 15)):
        surv_n *= 1 - (q45 if mm == 45 else q15) * LISTEN_SLOTS
        rows_n.append(dict(slot="%02d%02d" % (hh, mm), chance_of_silence_if_still_flying_in_range=round(surv_n, 3)))
    print("  with those rates, silence through 2115: %.3f, through 2215: %.3f, through 2315: %.3f" % (rows_n[1]["chance_of_silence_if_still_flying_in_range"], rows_n[3]["chance_of_silence_if_still_flying_in_range"], surv_n))

    watch = [r for r in R if r["source"] in ("BELLARTS", "ITASCA1", "ITASCA2") and r["gmt"] > "2013" and LISTEN.search(r["literal"])]
    by = dict(total=len(watch), naming_6210=[r["gmt"] for r in watch if re.search(r"62[01]\d", r["literal"])],
              naming_3105=[r["gmt"] for r in watch if "3105" in r["literal"]])
    first6210 = [r for r in R if r["source"] == "BELLARTS" and r["gmt"] >= "2013" and "6210" in r["literal"]][:4]
    print("\nentries after 2013 GMT that record listening or nothing heard: %d (last at %s)" % (by["total"], max(r["gmt"] for r in watch)))
    print("  naming 6210:", by["naming_6210"])
    print("  naming 3105:", by["naming_3105"])
    for r in first6210:
        print("  %s %s" % (r["gmt"], r["literal"][:110]))
    gaps, prev = [], mins("2013")
    for r in sorted(watch, key=lambda r: r["gmt"]):
        gaps.append((mins(r["gmt"]) - prev, r["gmt"]))
        prev = mins(r["gmt"])
    print("  longest gap between such entries: %d minutes (ending %s)" % max(gaps))

    surv, still, rows = 1.0, [], []
    for hh, mm in ((20, 45), (21, 15), (21, 45), (22, 15), (22, 45), (23, 15)):
        p = (p45 if mm == 45 else p15) * LISTEN_SLOTS
        surv *= 1 - p
        rows.append(dict(slot="%02d%02d" % (hh, mm), chance_a_call_is_logged=round(p, 2), chance_of_silence_if_still_flying_in_range=round(surv, 3)))
        print("  still flying and in range through %02d%02d: silence has chance %.3f" % (hh, mm, surv))
    json.dump(dict(calls_logged=times, slots=slots, chance_of_call_quarter_past=round(p15, 2), chance_of_call_quarter_to=round(p45, 2),
                   whole_night=dict(slots=night, chance_of_call_quarter_past=round(q15, 2), chance_of_call_quarter_to=round(q45, 2), silence=rows_n),
                   watch_after_2013=by, longest_gap_minutes=max(gaps)[0], silence=rows,
                   first_entries_naming_6210=[dict(gmt=r["gmt"], literal=r["literal"][:160]) for r in first6210]),
              open(os.path.join(O, "silence.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
