"""What sea was running at Gardner in the week of 2 to 9 July 1937?

The Gardner account needs the aircraft to stand on the reef, able to run an
engine, until the last reception rated credible (0718 GMT 8 July, Howland),
and to be gone from view when the Colorado's planes flew over on the morning
of 9 July (about 1800-2000 GMT): 35 to 37 hours. Surf is what is said to have
removed it.

The searching ships logged wind, state of the sea (a 0-9 code) and the
direction the swell came from, every hour. The Jacobson database has those
logs as one table (WEATHER.PDF on tighar.org). This script reads the table and
lists what was logged near Gardner, day by day, and in the 35-37 hours.

Writes out/seastate.json and out/seastate.png.
"""
import json
import math
import os
import re
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pymupdf
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "jacobson")
OUT = os.path.join(HERE, "out")
URL = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/WEATHER/WEATHER.PDF"
GARDNER = (-4.675, 360 - 174.518)
LAST_CREDIBLE, FLYOVER = "193707080718", "193707092000"
# The reef strip north of the Norwich City wreck lies on the island's west
# side and faces about west-north-west (sections 5 and 33).
STRIP_FACES = 285.0
POINTS = {"n": 0, "nxe": 11.25, "nne": 22.5, "nexn": 33.75, "ne": 45, "nexe": 56.25, "ene": 67.5,
          "exn": 78.75, "e": 90, "exs": 101.25, "ese": 112.5, "sexe": 123.75, "se": 135,
          "sexs": 146.25, "sse": 157.5, "sxe": 168.75, "s": 180, "sxw": 191.25, "ssw": 202.5,
          "swxs": 213.75, "sw": 225, "swxw": 236.25, "wsw": 247.5, "wxs": 258.75, "w": 270,
          "wxn": 281.25, "wnw": 292.5, "nwxw": 303.75, "nw": 315, "nwxn": 326.25, "nnw": 337.5,
          "nxw": 348.75}
# State of the sea as US ships logged it in 1937
SEA = {0: "calm", 1: "smooth", 2: "slight", 3: "moderate", 4: "rough", 5: "very rough"}


def dist_nm(la, lo):
    p1, p2 = math.radians(la), math.radians(GARDNER[0])
    dl = math.radians(lo - GARDNER[1])
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 3440.065 * math.asin(math.sqrt(a))


def load():
    os.makedirs(DATA, exist_ok=True)
    p = os.path.join(DATA, "WEATHER.PDF")
    if not os.path.exists(p):
        r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=180)
        r.raise_for_status()
        with open(p, "wb") as f:
            f.write(r.content)
    text = "\n".join(pg.get_text() for pg in pymupdf.open(p))
    obs = []
    pat = re.compile(r"^(\w+)\s+(1937\d{8})\s+(\S+)\s+(\S+)\s+(.{0,9}?)\s*(1937\d{8})\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(.*)$")
    for ln in text.splitlines():
        m = pat.match(ln)
        if not m:
            continue
        x = m.group(9).split()
        if len(x) < 8 or x[0].isdigit():      # a course-change row with no weather
            continue
        if re.fullmatch(r"[a-z]+", x[-1]) and x[-2].isdigit():
            sea, swell = int(x[-2]), x[-1]
        elif x[-1].isdigit():
            sea, swell = int(x[-1]), ""
        else:
            continue
        la, lo = float(m.group(7)), float(m.group(8))
        if la == 0 and lo == 0:
            continue
        ship = {"COLORAD": "Colorado", "LEX": "Lexington"}.get(m.group(1), m.group(1).title())
        obs.append({"ship": ship, "gmt": m.group(2), "lat": la, "lon": lo, "wind_from": x[0],
                    "wind_kt": float(x[1]), "sea": sea, "swell_from": swell, "nm": dist_nm(la, lo)})
    return obs


def summary(v):
    if not v:
        return {"n": 0}
    sw = [POINTS[o["swell_from"]] for o in v if o["swell_from"] in POINTS]
    # onshore if the swell comes from within 90 degrees of the way the reef faces
    onshore = [abs((s - STRIP_FACES + 180) % 360 - 180) < 90 for s in sw]
    return {"n": len(v), "ships": dict(Counter(o["ship"] for o in v)),
            "nearest_nm": round(min(o["nm"] for o in v)),
            "sea_codes": {str(k): c for k, c in sorted(Counter(o["sea"] for o in v).items())},
            "sea_max": max(o["sea"] for o in v),
            "wind_kt_median_max": [sorted(o["wind_kt"] for o in v)[len(v) // 2], max(o["wind_kt"] for o in v)],
            "swell_from": dict(Counter(o["swell_from"] for o in v).most_common()),
            "swell_onshore_at_strip": int(sum(onshore)), "swell_reports": len(sw)}


def main():
    os.makedirs(OUT, exist_ok=True)
    obs = load()
    res = {"observations": len(obs), "strip_faces_deg": STRIP_FACES, "sea_scale": SEA}
    res["window_last_signal_to_flyover"] = {
        "from_gmt": LAST_CREDIBLE, "to_gmt": FLYOVER, "hours": 36.7,
        "within_150_nm": summary([o for o in obs if LAST_CREDIBLE <= o["gmt"] <= FLYOVER and o["nm"] <= 150]),
        "within_300_nm": summary([o for o in obs if LAST_CREDIBLE <= o["gmt"] <= FLYOVER and o["nm"] <= 300]),
    }
    days = {}
    for d in range(2, 11):
        v = [o for o in obs if o["gmt"][:8] == "193707%02d" % d and o["nm"] <= 450]
        days["%d July" % d] = summary(v)
    res["by_day_within_450_nm"] = days
    wk = [o for o in obs if "193707020000" <= o["gmt"] < "193707100000"]
    res["week_within_300_nm"] = summary([o for o in wk if o["nm"] <= 300])
    res["week_within_450_nm"] = summary([o for o in wk if o["nm"] <= 450])
    res["colorado_closest"] = min((o for o in obs if o["ship"] == "Colorado"), key=lambda o: o["nm"])
    with open(os.path.join(OUT, "seastate.json"), "w") as f:
        json.dump(res, f, indent=1)

    # figure: every log entry within 450 nm, sea code against time, coloured by distance
    fig, ax = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
    v = [o for o in obs if "193707020000" <= o["gmt"] < "193707110000" and o["nm"] <= 450]
    t = [int(o["gmt"][6:8]) + (int(o["gmt"][8:10]) + int(o["gmt"][10:12]) / 60) / 24 for o in v]
    sc = ax[0].scatter(t, [o["sea"] for o in v], c=[o["nm"] for o in v], cmap="viridis_r", s=14)
    ax[0].set_yticks(range(0, 6))
    ax[0].set_yticklabels(["%d %s" % (k, SEA[k]) for k in range(0, 6)])
    ax[0].set_ylabel("state of the sea, as logged")
    fig.colorbar(sc, ax=ax, label="ship's distance from Gardner (nm)")
    sw = [(tt, POINTS[o["swell_from"]], o["nm"]) for tt, o in zip(t, v) if o["swell_from"] in POINTS]
    ax[1].scatter([s[0] for s in sw], [s[1] for s in sw], c=[s[2] for s in sw], cmap="viridis_r", s=14)
    ax[1].axhspan(STRIP_FACES - 90, STRIP_FACES + 90 if STRIP_FACES + 90 <= 360 else 360, color="#c44", alpha=0.12)
    ax[1].axhspan(0, (STRIP_FACES + 90) % 360, color="#c44", alpha=0.12)
    ax[1].text(2.05, 300, "swell from here would break on the strip", fontsize=8, color="#933")
    ax[1].set_ylim(0, 360)
    ax[1].set_yticks([0, 90, 180, 270, 360])
    ax[1].set_yticklabels(["N", "E", "S", "W", "N"])
    ax[1].set_ylabel("swell coming from")
    ax[1].set_xlabel("July 1937 (GMT)")
    for a in ax:
        a.axvspan(8 + (7 + 18 / 60) / 24, 9 + 20 / 24, color="k", alpha=0.07)
    ax[0].text(8.32, 4.4, "last credible signal\nto the flyover", fontsize=8)
    ax[0].set_title("Ships' logs within 450 nm of Gardner: sea and swell, 2-10 July 1937")
    fig.savefig(os.path.join(OUT, "seastate.png"), dpi=130, bbox_inches="tight")

    w = res["window_last_signal_to_flyover"]
    print("log entries with weather:", len(obs))
    print("last credible signal to flyover, within 150 nm:", json.dumps(w["within_150_nm"]))
    print("same, within 300 nm:", json.dumps(w["within_300_nm"]))
    for k, s in days.items():
        if s["n"]:
            print(" %-8s n %3d nearest %3d nm  sea %s  wind median/max %s  swell %s  onshore %d/%d" % (
                k, s["n"], s["nearest_nm"], s["sea_codes"], s["wind_kt_median_max"],
                dict(list(s["swell_from"].items())[:4]), s["swell_onshore_at_strip"], s["swell_reports"]))
        else:
            print(" %-8s no ship within 450 nm" % k)
    print("week, within 300 nm:", json.dumps(res["week_within_300_nm"]))
    print("week, within 450 nm:", json.dumps(res["week_within_450_nm"]))
    c = res["colorado_closest"]
    print("Colorado closest: %.0f nm at %s GMT, sea %d, wind %s %.0f kt, swell from %s" % (
        c["nm"], c["gmt"], c["sea"], c["wind_from"], c["wind_kt"], c["swell_from"]))


if __name__ == "__main__":
    main()
