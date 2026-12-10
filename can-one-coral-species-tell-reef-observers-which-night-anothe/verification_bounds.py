"""Bound observed watch yields when some scheduled target dates were never surveyed."""
import argparse
import csv
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

from replay import DAY
from scoring import write_csv
from source_data import ROOT, Site
from taiwan import REEFS, listed_visits, observed_dates


def records(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def parse(d):
    return date.fromisoformat(d)


def assess(dates, positive_dates, visited_dates):
    dates, positive_dates = set(dates), set(positive_dates)
    if dates & positive_dates:
        return "recorded_release"
    if dates and dates <= visited_dates:
        return "listed_visits_no_release"
    return "unknown"


def difference_bounds(reference, candidate, positives, visits):
    # Unknown dates in the intersection must have the same outcome for both watches.
    possible = []
    for a,b in ((0,0),(0,1),(1,0),(1,1)):
        zeros = (set() if a else reference) | (set() if b else candidate)
        if zeros & positives:
            continue
        blocked = zeros | (visits - positives)
        if (a and not reference - blocked) or (b and not candidate - blocked):
            continue
        possible.append(b-a)
    assert possible
    return min(possible),max(possible)


def benchmark(forecasts, releases, visits, *, study):
    summary, ledger = [], []
    for method in ("target_only","calendar","cue"):
        for rule in ("point","interval","next_two"):
            if rule=="next_two" and method!="target_only":
                continue
            group = []
            for row in forecasts:
                if not row["issue"]:
                    continue
                key = row["site_id"],row["moon"],row["target"]
                where = row["site_id"],row["moon"]
                issue = parse(row["issue"])
                if rule=="next_two":
                    lo, hi = issue+DAY,min(issue+2*DAY,parse(row["moon"])+14*DAY)
                elif rule=="point":
                    lo = hi = parse(row[method+"_night"])
                else:
                    lo,hi = parse(row[method+"_lo"]),parse(row[method+"_hi"])
                days = [lo+i*DAY for i in range((hi-lo).days+1)]
                yes = releases.get(key,set())
                listed = visits.get(where,set())
                state = assess(days, yes, listed)
                group.append(dict(study=study, method=method, rule=rule, reef=row["subsite"],
                                  site_id=row["site_id"], moon=row["moon"], target=row["target"],
                                  issue=issue,lo=lo,hi=hi,outcome=state,watch_nights=len(days),
                                  visit_dates_marked=sum(d in listed for d in days),
                                  target_releases_recorded=sum(d in yes for d in days)))
            ct = Counter(r["outcome"] for r in group)
            n, hits, misses = len(group), ct["recorded_release"], ct["listed_visits_no_release"]
            summary.append(dict(study=study,method=method,rule=rule,issues=n,confirmed_hits=hits,
                                listed_complete_nondetections=misses,unresolved=ct["unknown"],
                                lower=hits/n,upper=(n-misses)/n))
            ledger.extend(group)
    paired = []
    for rule in ("point","interval"):
        compare = [r for r in ledger if r["rule"]==rule]
        sets = defaultdict(dict)
        for r in compare:
            k = (r["site_id"],r["moon"],r["target"])
            sets[k][r["method"]] = {r["lo"]+i*DAY for i in range(r["watch_nights"])}
        for ref in ("target_only","calendar"):
            diffs, same = [], 0
            for k,w in sets.items():
                a,b = w[ref],w["cue"]
                same += int(a==b)
                diffs.append(difference_bounds(a,b,releases.get(k,set()),visits.get(k[:2],set())))
            n = len(diffs)
            low,high = sum(x for x,_ in diffs),sum(y for _,y in diffs)
            paired.append(dict(study=study,rule=rule,reference=ref,candidate="cue",issues=n,
                               identical_watches=same,guaranteed_equal=diffs.count((0,0)),
                               min_extra_hits=low,max_extra_hits=high,min_rate_difference=low/n,
                               max_rate_difference=high/n))
    return summary,ledger,paired


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--dates",type=Path,default=ROOT/".cache/lin2023.xlsx")
    cli.add_argument("--visits",type=Path,default=ROOT/".cache/lin2023.docx")
    cli.add_argument("--out",type=Path,default=ROOT/"results/verification")
    a = cli.parse_args()
    csd = records(ROOT/"results/community/csd/forecasts.csv")
    csd_dates = defaultdict(set)
    for r in records(ROOT/"results/csd/recorded_nights.csv"):
        csd_dates[r["site_id"],r["moon"],r["species"]].add(parse(r["night"]))
    rows, audit, bounds1 = benchmark(csd,csd_dates,{},study="CSD")
    test = records(ROOT/"results/taiwan/csd_all_many_forecasts.csv")
    site_ids = {r["subsite"]:int(r["site_id"]) for r in test}
    sites = {s:Site(site_ids[s],"Taiwan","Lyudao",s,22.6) for s in REEFS.values()}
    dates2, visits2 = defaultdict(set), defaultdict(set)
    for r in observed_dates(a.dates,sites):
        dates2[str(r["site"].id),str(r["moon"]),r["species"]].add(r["night"])
    for site,moon,day in listed_visits(a.visits,sites):
        visits2[str(site.id),str(moon)].add(day)
    second, checks, bounds2 = benchmark(test,dates2,visits2,study="Taiwan 2017–20")
    write_csv(a.out/"paired_bounds.csv",bounds1+bounds2)
    write_csv(a.out/"bounds.csv",rows+second)
    write_csv(a.out/"issued_watch_audit.csv",audit+checks)
    for r in rows+second:
        if r["method"]=="cue":
            print(r)


if __name__ == "__main__":
    main()
