#!/usr/bin/env python3
"""Every post-loss message that speaks of water, a reef or land, against the water over the reef strip.

msg281.py found that one famous message was copied as the reef strip began to flood. That was one message,
picked because it is famous. This lists every reception in TIGHAR's catalog whose reported content mentions
water, a reef, knee-deep, sinking or similar, whatever its rating, with the hindcast water depth over the
strip at the logged time, whether the water was rising, and the time to the nearest start of flooding.
Then it asks how often a randomly timed message would do as well. Writes out/water_messages.json"""
import os, re, json
from datetime import datetime
import numpy as np, pandas as pd
import catalog

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")
WORDS = r"water|reef|knee|sink|afloat|float|wet|tide|flood|surf|wading"

def entries():
    rows = []
    for n in range(1, 6):
        t = catalog.page(n)
        for blk in re.split(r"\|\s*\d+\s+Identifier\s*\|", t)[1:]:
            parts = [x.strip() for x in blk.split("|")]; e = {"Identifier": parts[0]}; i = 1
            while i < len(parts) - 1:
                if parts[i] in catalog.FIELDS[1:] and parts[i] not in e: e[parts[i]] = parts[i + 1]; i += 2
                else: i += 1
                if "Credibility" in e: break
            m = re.match(r"(\d{4})\b.{0,30}?July\s+(\d+)", e.get("Z Time/Date", ""))                 # start of the logged interval
            if not m: continue
            hh, mm, day = int(m.group(1)[:2]), int(m.group(1)[2:]), int(m.group(2))
            if hh > 23 or mm > 59: continue
            cred = e.get("Credibility", "").strip(". ").lower(); cls = "tx" if cred in ("n/a", "") else "not" if cred.startswith("not") else "credible" if cred.startswith("credible") else "uncertain" if cred.startswith("uncertain") else "other"
            rows.append(dict(id=e["Identifier"], gmt=datetime(1937, 7, day, hh, mm), z_field=e.get("Z Time/Date", ""), who=e.get("Agency/Person", "")[:50], where=e.get("Location", "")[:40], rating=cls, content=e.get("Content", "")))
    return rows

def main():
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]; out = dict(words=WORDS, cases={})
    for name, d in (("no_sea_level_change", 0.0), ("kanton_trend_back_to_1937", r["msl_1937_about_record_mean_m"])):
        dep = (t + d - z).clip(lower=0); wet = dep > 0.02; onset = dep.index[(wet & ~wet.shift(1, fill_value=False)).values]; hrs = (dep.index - dep.index[0]).total_seconds().values / 3600; on_h = (onset - dep.index[0]).total_seconds().values / 3600
        def look(when):
            h = (when - dep.index[0]).total_seconds() / 3600; now = float(np.interp(h, hrs, dep.values)); later = float(np.interp(h + 1, hrs, dep.values)); dt = on_h - h; j = int(np.argmin(np.abs(dt))); return now, later, float(dt[j])
        rows = []
        for e in entries():
            if e["rating"] == "tx" or not re.search(WORDS, e["content"], re.I) or not (dep.index[0] <= e["gmt"] <= dep.index[-1] - pd.Timedelta(hours=2)): continue
            now, later, dt = look(e["gmt"]); rows.append(dict(id=e["id"], gmt=e["gmt"].strftime("%d July %H%M"), z_field=e["z_field"][:40], who=e["who"], rating=e["rating"], depth_m=round(now, 2), depth_1h_later_m=round(later, 2), rising=bool(later > now + 0.02), hours_to_nearest_flood_onset=round(dt, 2), content=e["content"][:220]))
        # a randomly timed one-hour reception: how often is a flood onset within it, and how often is water present and rising?
        grid = dep.index[(dep.index >= dep.index[0]) & (dep.index <= dep.index[-1] - pd.Timedelta(hours=2))]; L = np.array([look(g) for g in grid[::3]])
        base = dict(share_of_hours_with_flood_onset_within_1h_after=round(float(((L[:, 2] >= 0) & (L[:, 2] <= 1)).mean()), 3), share_with_water_rising_over_next_hour=round(float((L[:, 1] > L[:, 0] + 0.02).mean()), 3), share_with_strip_bare_now=round(float((L[:, 0] == 0).mean()), 3))
        k = [x for x in rows if x["rating"] == "credible"]
        out["cases"][name] = dict(chance=base, messages=rows, credible_n=len(k), credible_rising=sum(x["rising"] for x in k), credible_onset_within_1h_after=sum(0 <= x["hours_to_nearest_flood_onset"] <= 1 for x in k), all_n=len(rows), all_rising=sum(x["rising"] for x in rows))
        print(name, base, "| credible:", len(k), "rising:", sum(x["rising"] for x in k), "| all:", len(rows), "rising:", sum(x["rising"] for x in rows))
        if d == 0.0:
            for x in rows: print(f"  {x['id']:8s} {x['gmt']} {x['rating']:9s} depth {x['depth_m']:.2f} -> {x['depth_1h_later_m']:.2f} onset in {x['hours_to_nearest_flood_onset']:+.1f} h | {x['who'][:28]:28s} | {x['content'][:120]}")
    json.dump(out, open(os.path.join(O, "water_messages.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
