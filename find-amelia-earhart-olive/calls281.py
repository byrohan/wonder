"""Who else was on the air while Hawaii copied the "281 north" message?

Navy Radio Wailupe copied, between 1130 and 1230 GMT on 5 July 1937,
"281 NORTH HOWLAND CALL KHAQQ BEYOND NORTH DONT HOLD WITH US MUCH LONGER
ABOVE WATER SHUT OFF": a keyed transmission, "extremely poor keying behind
carrier", "fragmentary phrases". The frequency is not in the record.

echo281.py found that no earlier official message holds the number or the
distinctive words. That test read message files. This one reads the radio
logs (what stations logged sending and hearing, minute by minute) and the
ships' deck logs (where each ship was), and asks three things:

1. What was sent in Morse to the aircraft inside that hour, and which words
   of the 281 text does it hold?
2. When did the words HOWLAND and NORTH first appear in a call to the
   aircraft?
3. Does 281 match anything about the ships that hour, read the same five
   ways msg281.py read the islands?

Sources: RADIOLOG/RADREST.PDF and WEATHER/WEATHER.PDF of the Jacobson
database on tighar.org. Writes out/calls281.json.
"""
import json
import math
import os
import re

import pymupdf
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "jacobson")
OUT = os.path.join(HERE, "out")
BASE = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/"
FILES = {"RADREST.PDF": "RADIOLOG/RADREST.PDF", "WEATHER.PDF": "WEATHER/WEATHER.PDF"}
TEXT = "281 NORTH HOWLAND CALL KHAQQ BEYOND NORTH DONT HOLD WITH US MUCH LONGER ABOVE WATER SHUT OFF"
WINDOW = ("1130", "1230")            # GMT, 5 July
HOWLAND = (0.807, -176.617)
TOL = 3.0                            # the tolerance msg281.py used
# words that mean the same thing in a radio log
SAME = {"CLNG": "CALL", "CLG": "CALL", "CALLING": "CALL", "CALLED": "CALL", "EARHART": "KHAQQ"}


def fetch(name):
    os.makedirs(DATA, exist_ok=True)
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        r = requests.get(BASE + FILES[name], headers={"User-Agent": "research-script/1.0"}, timeout=180)
        r.raise_for_status()
        with open(p, "wb") as f:
            f.write(r.content)
    return "\n".join(pg.get_text() for pg in pymupdf.open(p))


def logs():
    """Every record of the radio logs: day of July, start and end GMT, frequency, key flag, text, source."""
    out = []
    for blk in re.split(r"_{60,}", fetch("RADREST.PDF")):
        d = re.search(r"DATEZ:\s*07/(\d\d)/37\s+TIMEBZ:\s*(\d{4})", blk)
        s = re.search(r"SOURCE:\s*(\S+)\s+RECORD NO\.:\s*(\d+)", blk)
        if not d or not s:
            continue
        lit = re.search(r"LITERAL:(.*?)(?=TRANSLATION:|SOURCE:)", blk, re.S)
        tra = re.search(r"TRANSLATION:(.*?)(?=SOURCE:)", blk, re.S)
        e = re.search(r"TIMEEZ:\s*(\d{4})", blk)
        f = re.search(r"FREQUENCY:\s*([\d.]+)", blk)
        clean = lambda m: re.sub(r"\s+", " ", m.group(1)).strip() if m else ""
        out.append({"day": int(d.group(1)), "gmt": d.group(2), "end": e.group(1) if e else "",
                    "khz": float(f.group(1)) if f else None, "key": "KEY SIGNAL" in blk,
                    "source": s.group(1), "record": int(s.group(2)),
                    "literal": clean(lit), "translation": clean(tra)})
    return out


def words(s):
    return {SAME.get(w, w) for w in re.findall(r"[A-Z0-9]+", s.upper())}


def ships():
    """Hourly deck-log positions: ship -> list of (minutes since 1 July 0000 GMT, lat, lon east-positive)."""
    pat = re.compile(r"^(\w+)\s+1937(\d{2})(\d{2})(\d{2})(\d{2})\s+\S+\s+\S+\s+.{0,9}?\s*1937\d{8}\s+(-?[\d.]+)\s+(-?[\d.]+)")
    out = {}
    for ln in fetch("WEATHER.PDF").splitlines():
        m = pat.match(ln)
        if not m or m.group(2) != "07":
            continue
        la, lo = float(m.group(6)), float(m.group(7))
        if la == 0 and lo == 0:
            continue
        t = (int(m.group(3)) - 1) * 1440 + int(m.group(4)) * 60 + int(m.group(5))
        name = {"COLORAD": "Colorado", "LEX": "Lexington"}.get(m.group(1), m.group(1).title())
        out.setdefault(name, []).append((t, la, lo))
    return {k: sorted(set(v)) for k, v in out.items()}


def at(track, t):
    """Position at minute t, linear between log rows; None outside the log."""
    for a, b in zip(track, track[1:]):
        if a[0] <= t <= b[0] and b[0] - a[0] <= 180:
            w = (t - a[0]) / (b[0] - a[0]) if b[0] > a[0] else 0
            return a[1] + w * (b[1] - a[1]), a[2] + w * (b[2] - a[2])
    return None


def bearing_dist(la1, lo1, la2, lo2):
    """True bearing and great-circle distance (nm) from point 1 to point 2."""
    p1, p2, dl = math.radians(la1), math.radians(la2), math.radians(lo2 - lo1)
    y = math.sin(dl) * math.cos(p2)
    x = math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return math.degrees(math.atan2(y, x)) % 360, 2 * 3440.065 * math.asin(math.sqrt(a))


def readings(la, lo):
    """The five readings msg281.py gave each island."""
    b_from, nm = bearing_dist(HOWLAND[0], HOWLAND[1] % 360, la, lo)
    b_to, _ = bearing_dist(la, lo, HOWLAND[0], HOWLAND[1] % 360)
    return {"bearing from Howland": b_from, "bearing to Howland": b_to, "nm from Howland": nm,
            "statute miles from Howland": nm * 1.15078, "nm from equator": abs(la) * 60}


def main():
    os.makedirs(OUT, exist_ok=True)
    rec = logs()
    res = {"text": TEXT, "window_gmt_5_july": WINDOW, "log_records": len(rec)}
    target = words(TEXT)

    # 1. what was logged in and around the hour
    near = [r for r in rec if r["day"] == 5 and "1040" <= r["gmt"] <= "1300"]
    res["logged_1040_to_1300"] = [{k: r[k] for k in ("gmt", "end", "source", "record", "khz", "key", "literal")} for r in near]
    res["carriers_and_code_heard_1040_to_1300"] = [
        {"gmt": r["gmt"], "end": r["end"], "source": r["source"], "record": r["record"], "literal": r["literal"][:240]}
        for r in near if re.search(r"CARRIER|\bCW\b|DASHES", r["literal"].upper())]

    # 2. the Itasca's calls to the aircraft, 2 to 9 July
    calls = [r for r in rec if r["source"].startswith("ITASCA") and 2 <= r["day"] <= 9
             and re.search(r"EARHART|KHAQQ", r["literal"].upper())
             and re.search(r"CALL|CLNG|CLG|ITASCA TO|FRM ITASCA|FM ITASCA", r["literal"].upper())]
    worded = [r for r in calls if {"HOWLAND", "NORTH"} <= words(r["literal"])
              or re.search(r"\bNO SO HOWL", r["literal"].upper())]
    res["itasca_calls_to_aircraft_2_to_9_july"] = len(calls)
    res["of_those_with_howland_and_north"] = [
        {"day": r["day"], "gmt": r["gmt"], "khz": r["khz"], "key": r["key"], "record": r["record"],
         "literal": r["literal"][:200]} for r in worded]
    first = worded[0]
    res["first_call_with_howland_and_north"] = {
        "day": first["day"], "gmt": first["gmt"], "inside_window": first["day"] == 5 and WINDOW[0] <= first["gmt"] <= WINDOW[1],
        "words_of_281_text_in_it": sorted(target & words(first["literal"])),
        "words_of_281_text_not_in_it": sorted(target - words(first["literal"]))}
    # the same call as others copied it off 3105
    heard = [r for r in rec if r["day"] == 5 and "1213" <= r["gmt"] <= "1300" and not r["source"].startswith("ITASCA")
             and re.search(r"ITASCA|NRUI", r["literal"].upper()) and re.search(r"KHAQQ|PLANE|EARHART", r["literal"].upper())
             and re.search(r"DASH|INSTRUC", r["literal"].upper())]
    res["that_call_as_others_heard_it"] = [{"gmt": r["gmt"], "source": r["source"], "record": r["record"],
                                           "literal": r["literal"][:200]} for r in heard]

    # 3. the number against the ships
    sh = ships()
    t0 = 4 * 1440 + 11 * 60 + 30
    table, family = {}, []
    for name in ("Itasca", "Swan", "Colorado"):
        table[name] = {}
        for dt in (0, 30, 60):
            p = at(sh[name], t0 + dt)
            if not p:
                continue
            rd = readings(*p)
            table[name]["%02d%02d" % divmod(690 + dt, 60)] = {"lat": round(p[0], 3), "lon_east": round(p[1], 3),
                                                             **{k: round(v, 1) for k, v in rd.items()}}
        # every value each reading takes during the hour, minute by minute
        for k in readings(0, 0):
            vals = [readings(*at(sh[name], t0 + m))[k] for m in range(0, 61) if at(sh[name], t0 + m)]
            family.append((name, k, min(vals), max(vals)))
    res["ships_in_the_hour"] = table
    res["readings_within_3_of_281_during_the_hour"] = [
        {"ship": n, "reading": k, "from": round(lo, 1), "to": round(hi, 1)}
        for n, k, lo, hi in family if lo - TOL <= 281 <= hi + TOL]
    # look-elsewhere: what share of the numbers 100..400 would match some reading of some ship in the hour
    hit = [n for n in range(100, 401) if any(lo - TOL <= n <= hi + TOL for _, _, lo, hi in family)]
    it = [n for n in range(100, 401) if any(lo - TOL <= n <= hi + TOL for s, _, lo, hi in family if s == "Itasca")]
    one = [n for n in range(100, 401) if any(lo - TOL <= n <= hi + TOL for s, k, lo, hi in family
                                            if s == "Itasca" and k == "bearing from Howland")]
    res["share_of_numbers_100_to_400_matching"] = {
        "the Itasca's bearing from Howland in the hour": round(len(one) / 301, 3),
        "any of five readings of the Itasca": round(len(it) / 301, 3),
        "any of five readings of the three ships": round(len(hit) / 301, 3)}
    # how often in the week the Itasca bore 281 from Howland
    wk = [readings(*p)["bearing from Howland"] for m in range(2 * 1440, 9 * 1440, 10)
          for p in [at(sh["Itasca"], m)] if p]
    res["share_of_3_to_9_july_with_itasca_bearing_281_from_howland"] = round(
        sum(abs((b - 281 + 180) % 360 - 180) <= TOL for b in wk) / len(wk), 3)

    with open(os.path.join(OUT, "calls281.json"), "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("logged_1040_to_1300",)}, indent=1))


if __name__ == "__main__":
    main()
