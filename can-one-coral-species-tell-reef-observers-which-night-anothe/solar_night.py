"""Replay recorded after-sunset spawning starts and quantify usable clock-time notice."""
import argparse
import openpyxl
from collections import Counter, defaultdict
from dataclasses import replace
from datetime import datetime, time, timedelta, timezone
from pathlib import Path
from statistics import median

from conditional_shift import run
from maldives import closest_moon
from replay import DAY, make_cycles, replay
from scoring import compare_methods, width_curve, write_csv, write_json
from source_data import ROOT, get_workbook, index, load_observations, table


def classify(row):
    clock = row["Start_time"].strip()
    if not clock:
        return "end_only" if row["End_time"].strip() else "no_clock"
    stamp = time.fromisoformat(clock)
    if stamp >= row["Sunset"]:
        return "evening"
    return "predawn" if stamp < row["Sunrise"] else "daytime"


def read(path):
    verified, _, _ = load_observations(path)
    book = openpyxl.load_workbook(get_workbook(path), read_only=True, data_only=True)
    try:
        raw = index(table(book, "tblSpawningObservations"), "Obs_ID")
    finally:
        book.close()
    sources = Counter()
    evening, overnight, clocks = [], [], defaultdict(list)
    for r in verified:
        if not r.confirmed_release:
            continue
        item = raw[r.obs_id]
        label = classify(item)
        sources[label] += 1
        if label not in {"evening", "predawn"}:
            continue
        if label == "evening":
            evening.append(r)
            tz = timezone(timedelta(hours=item["Timezone"]))
            clock = datetime.combine(r.night, time.fromisoformat(r.start.strip()), tzinfo=tz)
            clocks[r.site.id, r.species, r.night].append(clock)
            overnight.append(r)
        else:
            sunset_night = r.night - DAY
            moon = closest_moon(sunset_night, item["Timezone"])
            overnight.append(replace(r, night=sunset_night, moon=moon, phase=(sunset_night-moon).days))
    return evening, overnight, clocks, dict(sources)


def describe(rows):
    stats = compare_methods(rows)
    _, widths = width_curve(rows)
    stats.update({r["method"] + "_width_at_80": r["mean_nights"] for r in widths if r["coverage"] == .8})
    stats["sites_scored"] = len({(r["country"], r["site"]) for r in rows if r["status"] == "advance"})
    return stats


def paired_clocks(rows, clocks):
    output = []
    for r in rows:
        if r["status"] != "advance":
            continue
        cue = min(clocks[r["site_id"], r["cue"], r["issue"]])
        first = min(clocks[r["site_id"], r["target"], r["target_first"]])
        midnight = datetime.combine(r["issue"] + DAY, time.min, tzinfo=cue.tzinfo)
        assert cue < midnight < first
        output.append(dict(site=r["site"], subsite=r["subsite"], site_id=r["site_id"], season=r["season"],
                           moon=r["moon"], cue=r["cue"], target=r["target"], cue_clock=cue,
                           issue_at_midnight=midnight, target_clock=first, calendar_night=r["calendar_night"],
                           cue_night=r["cue_night"], civil_nights=(first.date()-cue.date()).days,
                           from_cue_hours=(first-cue).total_seconds()/3600,
                           after_issue_hours=(first-midnight).total_seconds()/3600))
    return output


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path)
    cli.add_argument("--out", type=Path, default=ROOT / "results/solar")
    args = cli.parse_args()
    evening, overnight, clocks, counts = read(args.source)
    result = {"verified_release_starts": counts}
    for name, records in [("evening", evening), ("sunset_label_including_predawn", overnight)]:
        cycles = make_cycles(records)
        for policy, pair in [("fixed", replay(cycles)), ("many", run(cycles, "many"))]:
            policies, rows = pair
            key = name + "_" + policy
            result[key] = describe(rows)
            result[key]["policy_target_seasons"] = len({(p["site_id"],p["season"],p["target"]) for p in policies})
            if name == "evening":
                timed = paired_clocks(rows, clocks)
                write_csv(args.out / (key + "_clock_pairs.csv"), timed)
                for which in ("from_cue_hours", "after_issue_hours"):
                    hours = [r[which] for r in timed]
                    result[key][which] = dict(n=len(hours), median=median(hours), minimum=min(hours),
                                              at_least_24=sum(h >= 24 for h in hours),
                                              at_least_48=sum(h >= 48 for h in hours))
                write_csv(args.out / (key + "_forecasts.csv"), rows, list(dict.fromkeys(k for r in rows for k in r)))
            print(key, result[key]["advance"], result[key]["targets"],
                  result[key]["calendar_mae"], result[key]["cue_mae"])
    write_json(args.out / "summary.json", result)


if __name__ == "__main__":
    main()
