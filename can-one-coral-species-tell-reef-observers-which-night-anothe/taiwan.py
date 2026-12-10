"""Freeze CSD models in 2016 and test them on 2017–20 surveys of the same two reefs."""
import argparse
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import ephem
import openpyxl
from calibrated_watches import add_target_calendar
from conditional_shift import run
from field_effort import fetch
from maldives import closest_moon
from replay import Cycle, DAY, LAST_PHASE, make_cycles, replay
from scoring import compare_methods, width_curve, write_csv, write_json
from source_data import ROOT, load_observations

BASE = "https://static-content.springer.com/esm/art%3A10.1007%2Fs00338-023-02349-9/MediaObjects/"
S1 = (BASE+"338_2023_2349_MOESM1_ESM.docx", "7ecaa188b03a88c0c3f620275aa12b8acdad078ca0f81ada29ebe0507ae10d2f")
S2 = (BASE+"338_2023_2349_MOESM2_ESM.xlsx", "a45e678ce0177c5e2a865ca08252eed11f49067ba8bef743bdd1099f885693a4")
FOCAL = {"Acropora hyacinthus", "Acropora gemmifera", "Dipsastraea speciosa", "Favites pentagona"}
REEFS = {"North": "Gonggan", "South": "Dabaisha"}
FREEZE = date(2016, 12, 17)


def observed_dates(path, sites):
    data = []
    workbook = openpyxl.load_workbook(fetch(path, *S2), read_only=True, data_only=True)
    try:
        for sheet in workbook:
            rows = iter(sheet.values)
            species = next(rows)[0]
            assert species in FOCAL
            next(rows)
            header = next(rows)
            assert header[4:7] == ("Days after full moon", "Minutes after sunset", "Number of spawning colonies recorded")
            for row_num, values in enumerate(rows, 4):
                if values[0] is None:
                    assert not any(v is not None for v in values)
                    continue
                site, timestamp, year, month, phase, minutes, n = values[:7]
                night = timestamp.date()
                moon = closest_moon(night, 8)
                assert (night-moon).days == phase and year == night.year and month == night.strftime("%B")
                assert n > 0 and (minutes == "n.a." or minutes > 0)
                data.append(dict(site=sites[site], moon=moon, species=species, night=night, n=n,
                                 sheet=sheet.title, row=row_num, timed=minutes != "n.a."))
    finally:
        workbook.close()
    assert len({(r["site"],r["species"],r["night"]) for r in data}) == len(data)
    return data


def listed_visits(path, sites):
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(fetch(path, *S1)) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    table, = root.findall(".//w:tbl", ns)
    rows = []
    for row in table.findall("w:tr", ns):
        rows.append(["".join(t.text or "" for t in cell.findall(".//w:t", ns)).strip()
                     for cell in row.findall("w:tc", ns)])
    assert rows[1][2:] == ["April", "May", "June"]
    columns = [(m, p) for m, last in [(4,11), (5,11), (6,7)] for p in range(last+1)]
    assert rows[2][2:] == [str(p) if p else "FM" for _,p in columns]
    visits = set()
    for row in rows[3:]:
        if row[0]:
            year = int(row[0])
        site = sites[REEFS[row[1]]]
        for (month, phase), symbol in zip(columns, row[2:], strict=True):
            assert symbol in ("", "●")
            if not symbol:
                continue
            start = datetime(year, month, 1) - timedelta(hours=8)
            instant = ephem.next_full_moon(start).datetime() + timedelta(hours=8)
            moon = instant.date()
            # April–June grid: one local full moon per contributing month.
            following = ephem.next_full_moon(moon + 2*DAY).datetime() + timedelta(hours=8)
            assert moon.month == month and following.month != month
            visits.add((site, moon, moon + phase*DAY))
    return visits


def cycles_for(data, visits):
    by_cycle = defaultdict(lambda: defaultdict(set))
    for site, moon, _ in visits:
        by_cycle[site, moon]  # Retain surveyed cycles with no focal positive.
    for r in data:
        by_cycle[r["site"], r["moon"]][r["species"]].add(r["night"])
    return [Cycle(s,m,{t:tuple(sorted(ds)) for t,ds in series.items()}) for (s,m),series in sorted(by_cycle.items())]


def score(rows, visits, day_data):
    stats = compare_methods(rows)
    _, matched = width_curve(rows)
    stats.update({m["method"]+"_width_at_80":m["mean_nights"] for m in matched if m["coverage"] == .8})
    paired = [r for r in rows if r["status"] == "advance"]
    if paired and "target_only_night" in paired[0]:
        stats["target_only_mae"] = sum(abs((r["target_only_night"]-r["target_first"]).days) for r in paired)/len(paired)
    stats["status"] = dict(Counter(r["status"] for r in rows))
    for r in rows:
        if not r["issue"]:
            continue
        for model in ("calendar", "cue"):
            d = r[model+"_night"]
            v = (r["subsite"], r["moon"], d)
            key = "recorded_target" if (*v, r["target"]) in day_data else "listed_visit_no_target" if v in visits else "visit_unlisted"
            field = model + "_point_" + key
            stats[field] = stats.get(field, 0) + 1
    return stats


def evaluate(train, test, visits, positives, prefix, out):
    assert all(c.moon + LAST_PHASE*DAY < FREEZE for c in train)
    assert all(c.moon.year >= 2017 for c in test)
    result = {}
    for method in ("fixed", "many"):
        both = train + test
        if method == "fixed":
            policies, rows = replay(both, first_test_season=2017, freeze_by=FREEZE)
        else:
            policies, rows = run(both, "many", first_test=2017, freeze_by=FREEZE)
            add_target_calendar(both, rows)
        rows = [r for r in rows if r["target"] in FOCAL]
        policies = [r for r in policies if r["target"] in FOCAL]
        result[method] = score(rows, visits, positives)
        for reef in REEFS.values():
            result[method + "_" + reef] = score([r for r in rows if r["subsite"] == reef], visits, positives)
        keys = list(dict.fromkeys(k for r in rows for k in r))
        write_csv(out / f"{prefix}_{method}_forecasts.csv", rows, keys)
        write_csv(out / f"{prefix}_{method}_policies.csv", policies)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path)
    cli.add_argument("--dates", type=Path, default=ROOT / ".cache/lin2023.xlsx")
    cli.add_argument("--visits", type=Path, default=ROOT / ".cache/lin2023.docx")
    cli.add_argument("--out", type=Path, default=ROOT / "results/taiwan")
    args = cli.parse_args()
    csd,_,_ = load_observations(args.source)
    csd = [r for r in csd if r.confirmed_release and r.site.site == "Lyudao" and r.site.subsite in REEFS.values()]
    assert max(r.night.year for r in csd) == 2016
    sites = {r.site.subsite:r.site for r in csd}
    supplement = observed_dates(args.dates, sites)
    visits = listed_visits(args.visits, sites)
    old = [r for r in supplement if r["night"].year <= 2016]
    new = [r for r in supplement if r["night"].year >= 2017]
    old_visits = {v for v in visits if v[1].year <= 2016}
    new_visits = visits - old_visits
    test = cycles_for(new, new_visits)
    positive_days = {(r["site"].subsite,r["moon"],r["night"],r["species"]) for r in new}
    monitored = {(s.subsite,m,d) for s,m,d in new_visits}
    archive = {(r.site.subsite,r.species,r.night) for r in csd if r.species in FOCAL}
    supp = {(r["site"].subsite,r["species"],r["night"]) for r in old}
    audit = dict(workbook_species_dates=len(supplement), workbook_pre2017=len(old), workbook_holdout=len(new),
                 csd_focal_nights=len(archive), overlapping_old_nights=len(archive & supp),
                 old_positive_dates_unlisted=sum((r["site"],r["moon"],r["night"]) not in old_visits for r in old),
                 test_positive_dates_unlisted=sum((r["site"],r["moon"],r["night"]) not in new_visits for r in new),
                 test_unlisted_positive_visits=len({(r["site"],r["moon"],r["night"]) for r in new}-new_visits),
                 test_listed_visits=len(new_visits), test_cycles=len(test),
                 test_firsts=sum(len(c.dates) for c in test), missing_clocks_test=sum(not r["timed"] for r in new))
    all_train = make_cycles(csd)
    focal_train = make_cycles([r for r in csd if r.species in FOCAL])
    result = {}
    for name, train in [("csd_all", all_train), ("csd_focal", focal_train),
                        ("supplement_focal", cycles_for(old, old_visits))]:
        result[name] = evaluate(train, test, monitored, positive_days, name, args.out)
    result["holdout_grid_sensitivity"] = {}
    for label, keep in [
        ("both_tables", [r for r in new if (r["site"],r["moon"],r["night"]) in new_visits]),
        ("reported_clock", [r for r in new if r["timed"]]),
    ]:
        restricted = cycles_for(keep, new_visits)
        for m, rows in [
            ("fixed", replay(all_train+restricted, first_test_season=2017, freeze_by=FREEZE)[1]),
            ("many", run(all_train+restricted,"many",first_test=2017,freeze_by=FREEZE)[1]),
        ]:
            result["holdout_grid_sensitivity"][label+"_"+m] = compare_methods([r for r in rows if r["target"] in FOCAL])
    firsts = []
    for c in test:
        for sp,ds in sorted(c.dates.items()):
            earlier = [other[0] for other_sp, other in c.dates.items() if other_sp!=sp and other[0]<ds[0]]
            firsts.append(dict(reef=c.site.subsite,moon=c.moon,target=sp,first=ds[0],
                               listed_visit=(c.site,c.moon,ds[0]) in visits,
                               prior_date_listed=(c.site,c.moon,ds[0]-DAY) in visits,
                               earliest_cue=min(earlier,default=None)))
    write_csv(args.out / "holdout_firsts.csv", firsts)
    write_csv(args.out / "holdout_visits.csv", [dict(reef=s.subsite,moon=m,night=d,
              recorded_focal_species=sum(v["site"]==s and v["night"]==d for v in new))
              for s,m,d in sorted(new_visits)])
    audit["test_firsts_with_earlier_focal_record"] = sum(r["earliest_cue"] is not None for r in firsts)
    write_json(args.out / "source_audit.json", audit)
    write_json(args.out / "summary.json", result)
    for name in ("csd_all", "csd_focal", "supplement_focal"):
        stats = result[name]
        for m in ("fixed", "many"):
            r = stats[m]
            print(name, m, r["advance"], r["targets"], r.get("calendar_mae"), r.get("cue_mae"))
    print(audit)


if __name__ == "__main__":
    main()
