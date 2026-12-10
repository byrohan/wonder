"""Predict next-night first recorded detections conditional on a standardized reef visit."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from math import log2
from pathlib import Path
from statistics import mean

import ephem
from conditional_shift import history
from replay import DAY
from scoring import write_csv, write_json
from source_data import ROOT, Site
from taiwan import FOCAL, REEFS, cycles_for, listed_visits, observed_dates

MODELS = ("local_rate", "lunar", "lunar_effort", "lunar_effort_cues")
TAXA = sorted(FOCAL)


def past_roster(records, visits):
    past = [r for r in records if r["night"].year <= 2016]
    old_visits = {v for v in visits if v[1].year <= 2016}
    cycles = cycles_for(past, old_visits)
    roster = defaultdict(list)
    for site in sorted({c.site for c in cycles}):
        _, _, ranks = history([c for c in cycles if c.site == site])
        for target, cue in sorted(ranks):
            roster[site, target].append(cue)
    return roster


def candidates(records, visits, sites, roster):
    observed = defaultdict(set)
    for r in records:
        observed[r["site"],r["moon"],r["night"]].add(r["species"])
    rows = []
    # Generate the whole scheduled month/phase range even on nights with no listed dive.
    for year in range(2010,2021):
        for month, last in ((4,11), (5,11), (6,7)):
            start = datetime(year,month,1)-timedelta(hours=8)
            moon = (ephem.next_full_moon(start).datetime()+timedelta(hours=8)).date()
            for site in sites:
                first, previous_visits = {}, 0
                for phase in range(last+1):
                    night = moon + phase*DAY
                    key = site, moon, night
                    tonight = observed[key]
                    for target in TAXA:
                        if target in first:
                            continue
                        cues = roster.get((site,target), [])
                        states = tuple(0 if cue not in first else 1 if first[cue] == night-DAY else 2 for cue in cues)
                        rows.append(dict(site=site.subsite, moon=moon, phase=phase, year=year, month=month,
                                         issue=night-DAY, night=night, target=target, previous_visits=previous_visits,
                                         cues=tuple(cues), states=states, surveyed=key in visits,
                                         observed=int(target in tonight)))
                    # Reveal this night's visit and detections only after forecasting it.
                    for species in tonight:
                        first.setdefault(species,night)
                    previous_visits += int(key in visits or bool(tonight))
    return rows


def predict(row, sample):
    """Only pre-2017 examples for this reef and target are passed as sample."""
    parent = (sum(r["observed"] for r in sample)+.5) / (len(sample)+1)
    lunar = [2. ** (-abs(row["phase"]-r["phase"])-abs(row["month"]-r["month"])) for r in sample]
    effort = [w * 2. ** -abs(min(row["previous_visits"],2)-min(r["previous_visits"],2))
              for w,r in zip(lunar,sample,strict=True)]
    states = row["states"]
    with_cues = list(effort)
    if any(states):
        ratios = [2. ** -sum(a != b for a,b in zip(states,r["states"],strict=True)) for r in sample]
        with_cues = [w*k for w,k in zip(effort,ratios,strict=True)]
        # Preserve support mass, so all three models share the same two-visit prior.
        scale = sum(effort)/sum(with_cues)
        with_cues = [w*scale for w in with_cues]
    scores = {"local_rate": parent}
    for m, w in zip(MODELS[1:], (lunar, effort, with_cues), strict=True):
        scores[m] = (sum(weight*r["observed"] for weight,r in zip(w,sample,strict=True)) + 2*parent)/(sum(w)+2)
    return scores


def metrics(rows):
    if not rows:
        return dict(trials=0, positives=0)
    totals = dict(trials=len(rows), positives=sum(r["observed"] for r in rows),
                  reef_visits=len({(r["site"],r["night"]) for r in rows}),
                  reef_cycles=len({(r["site"],r["moon"]) for r in rows}))
    for m in MODELS:
        error = [(r[m]-r["observed"])**2 for r in rows]
        totals[m+"_brier"] = mean(error)
        totals[m+"_logloss_bits"] = mean(-log2(r[m] if r["observed"] else 1-r[m]) for r in rows)
        totals[m+"_expected"] = sum(r[m] for r in rows)
    totals["cue_minus_effort_brier"] = totals["lunar_effort_cues_brier"]-totals["lunar_effort_brier"]
    totals["cue_minus_effort_bits"] = totals["lunar_effort_cues_logloss_bits"]-totals["lunar_effort_logloss_bits"]
    return totals


def run(records, visits, sites):
    roster = past_roster(records, visits)
    rows = candidates(records,visits,sites,roster)
    historical = defaultdict(list)
    for r in rows:
        if r["year"] <= 2016 and r["surveyed"]:
            historical[r["site"],r["target"]].append(r)
    test = [r for r in rows if r["year"] > 2016]
    for r in test:
        sample = historical[r["site"],r["target"]]
        assert sample and max(v["night"] for v in sample) < r["issue"]
        r.update(predict(r,sample))
        r["training_trials"] = len(sample)
    return test, roster, sum(map(len,historical.values()))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--dates", type=Path, default=ROOT / ".cache/lin2023.xlsx")
    cli.add_argument("--visits", type=Path, default=ROOT / ".cache/lin2023.docx")
    cli.add_argument("--out", type=Path, default=ROOT / "results/survey_risk")
    args = cli.parse_args()
    sites = {s:Site(i,"Taiwan","Lyudao",s,22.6) for i,s in enumerate(sorted(REEFS.values()),1)}
    records = observed_dates(args.dates, sites)
    visits = listed_visits(args.visits, sites)
    test, roster, n = run(records, visits, sites.values())
    checked = [r for r in test if r["surveyed"]]
    after = [r for r in checked if any(r["states"])]
    tables = []
    for group, rows in (("all",checked),("earlier_eligible_species",after),("no_earlier_eligible_species",[r for r in checked if not any(r["states"])])):
        tables.append(dict(group=group, stratum="all", **metrics(rows)))
        for label,values in (("site",sorted(sites)),("year",list(range(2017,2021)))):
            for value in values:
                tables.append(dict(group=group,stratum=str(value),**metrics([r for r in rows if r[label]==value])))
        for year in range(2017,2021):
            tables.append(dict(group=group,stratum="without_"+str(year),**metrics([r for r in rows if r["year"]!=year])))
    keys = list(dict.fromkeys(k for r in tables for k in r))
    write_csv(args.out / "scores.csv", tables, keys)
    audit = dict(earlier_listed_training_trials=n, heldout_candidate_trials=len(test), heldout_marked_trials=len(checked),
                 unlisted_firsts=sum(r["observed"] for r in test if not r["surveyed"]),
                 eligible_cues={s.subsite:{t:roster.get((s,t),[]) for t in TAXA} for s in sites.values()})
    write_json(args.out / "audit.json", audit)
    for r in test:
        r["cues"] = "|".join(r["cues"])
        r["states"] = "|".join(map(str,r["states"]))
    # Actual outcome is defined only at a listed visit or a documented positive.
    for r in test:
        if not r["surveyed"] and not r["observed"]:
            r["observed"] = None
    write_csv(args.out / "nightly_predictions.csv", test)
    print(audit)
    for r in tables:
        if r["stratum"]=="all":
            print(r)


if __name__ == "__main__":
    main()
