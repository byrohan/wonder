"""Reconstruct effort-coded, reef-specific field calendars in Florida and Utila."""
import argparse
import csv
import hashlib
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import date
from pathlib import Path

from conditional_shift import run as run_multi
from maldives import closest_moon
from replay import Cycle, DAY, replay
from scoring import compare_methods, write_csv, write_json
from source_data import ROOT, Site

FLORIDA = {
    2020: (48481, "a29997c1e18613bb2e4c80e996c8d26ad19781f88a4ec9b5ec89dca3bd4b9933"),
    2021: (37530, "a9ccaf2d6532ebafc2a982726c4d3bba0c6646ea47414e603c535cbe855aafd2"),
    2022: (48086, "b8a82d85d475eb96cf8e85c5f8200eed9151a1f9352d42627d7eb48a3356ea66"),
    2023: (56871, "060558404bea5b974d3adfc2ffaf2bd0f8a5ca43c83bc89b07d6a7258ca429bb"),
    2024: (67043, "273700c69472be1b1c3a2471f3dc5fafc017fae0ddfceda4b19b3a096334b939"),
    2025: (72383, "746f82dc0ffe1e18773edf892c2f1139cb2717d2497c2dfadbd58ce5174424e8"),
}
STATUS_COLUMNS = {(2020, 8): 363, (2020, 9): 347, (2021, 5): 294, (2022, 8): 350,
                  (2023, 10): 330, (2024, 11): 331, (2025, 11): 315}
UTILA = ("https://ndownloader.figshare.com/files/56875604",
         "e94a076f6bae666fd2d52efb401106bfc8cfb9c677cb960143eda202654c0705")
NAMES = dict(APAL="Acropora palmata", ACER="Acropora cervicornis", OFAV="Orbicella faveolata",
             PSTR="Pseudodiploria strigosa", MCAV="Montastraea cavernosa", CNAT="Colpophyllia natans",
             PCLI="Pseudodiploria clivosa", SSID="Siderastrea siderea", EFAS="Eusmilia fastigiata",
             DLAB="Diploria labyrinthiformis")


@dataclass(frozen=True)
class Entry:
    site: str
    species: str
    night: date
    moon: date
    observed: bool
    origin: str


def fetch(path, url, digest):
    path.parent.mkdir(exist_ok=True, parents=True)
    if not path.exists():
        temp = path.with_suffix(".partial")
        subprocess.run(["curl", "-fLsS", "--retry", "2", "--max-time", "90", url, "-o", str(temp)], check=True)
        if hashlib.sha256(temp.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest mismatch for {url}")
        temp.replace(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Cached file digest mismatch for {path}")
    return path


def florida(pdf_dir=None):
    entries, signs = [], defaultdict(list)
    with (ROOT / "sources/florida_observation_tables.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            year, page = int(r["year"]), int(r["page"])
            night = date.fromisoformat(f"{year}-{r['date']}")
            for token in r["observed"].split():
                code, sign = token[:-1], token[-1]
                assert sign in "+-" and r["origin"] in {"wild", "outplant", "nursery"}
                signs[year, page].append(sign == "+")
                entries.append(Entry(r["reef"], NAMES[code], night, closest_moon(night, -4),
                                     sign == "+", r["origin"]))
    if pdf_dir:
        import pymupdf
        assert set(STATUS_COLUMNS) == signs.keys()
        for (year, page), x in STATUS_COLUMNS.items():
            nd, digest = FLORIDA[year]
            src = f"https://repository.library.noaa.gov/view/noaa/{nd}/noaa_{nd}_DS1.pdf"
            with pymupdf.open(fetch(pdf_dir / f"{year}.pdf", src, digest)) as doc:
                words = sorted(doc[page - 1].get_text("words"), key=lambda w: w[1])
            flags = [w[4].lower().rstrip("*") == "yes" for w in words
                     if abs((w[0] + w[2]) / 2 - x) < 12 and w[4].lower().rstrip("*") in {"yes", "no"}]
            assert flags == signs[year, page], (year, page, flags)
    return entries


def utila(path):
    entries = []
    with fetch(path, *UTILA).open(encoding="latin1", newline="") as f:
        for r in csv.DictReader(f):
            if not r["Year"].strip():
                continue
            night = date(int(r["Year"]), int(r["Month"]), int(r["Day"]))
            species = r["Coral species"].strip().replace("_", " ")
            flag = r["Spawning observed?"].strip().lower()
            assert flag in {"yes", "no"} and int(r["Number of colonies monitored"]) > 0
            assert r["Start of monitoring (local time)"] and r["End of monitoring (local time)"]
            if flag == "yes":
                assert r["Spawning from (local time)"]
                assert int(r["Number of colonies that spawned"]) > 0
            entries.append(Entry(r["Site"].strip(), species, night, closest_moon(night, -6),
                                 flag == "yes", "wild"))
    return entries


def analyze(entries):
    # Multiple groups of the same species on the same reef/date are one trial.
    # A positive for any group means release was observed at the reef.
    daily = {}
    for r in entries:
        key = (r.site, r.moon, r.species, r.night)
        daily[key] = daily.get(key, False) or r.observed
    reefs = {s: Site(i, "", s, s, 1.) for i, s in enumerate(sorted({r.site for r in entries}), 1)}
    series, by_moon = defaultdict(lambda: defaultdict(list)), defaultdict(list)
    for (site, moon, species, night), value in sorted(daily.items()):
        targets = series[site, moon]  # Retain all-negative cycles.
        if value:
            targets[species].append(night)
            by_moon[moon].append((site, species, night))
    cycles = [Cycle(reefs[s], moon, {t: tuple(ds) for t, ds in targets.items()})
              for (s, moon), targets in sorted(series.items())]
    firsts = []
    for c in cycles:
        for t, days in c.dates.items():
            first = min(days)
            leads = [(first - d).days for s, other, d in by_moon[c.moon]
                     if other != t and d < first and s == c.site.site]
            pooled = [(first - d).days for _, other, d in by_moon[c.moon] if other != t and d < first]
            previous = daily.get((c.site.site, c.moon, t, first - DAY))
            assert previous is not True
            firsts.append(dict(reef=c.site.site, moon=c.moon, target=t, first=first,
                               target_previous_date="survey_no" if previous is False else "missing",
                               max_same_reef_lead=max(leads, default=0),
                               max_any_reef_lead=max(pooled, default=0)))
    summary = dict(source_rows=len(entries), species_nights=len(daily), yes=sum(daily.values()),
                   no=len(daily)-sum(daily.values()), reefs=len(reefs), cycles=len(cycles),
                   reef_visits=len({(s,d) for s,_,_,d in daily}), target_firsts=len(firsts))
    for days in (1, 2):
        for field in ("same_reef", "any_reef"):
            summary[f"{field}_at_least_{days}"] = sum(
                r[f"max_{field}_lead"] >= days for r in firsts)
    summary["firsts_with_prior_night_survey_no"] = sum(
        r["target_previous_date"] == "survey_no" for r in firsts)
    summary["same_reef_cue_and_prior_night_survey_no"] = sum(
        r["max_same_reef_lead"] > 0 and r["target_previous_date"] == "survey_no" for r in firsts)
    for method, (policies, rows) in [("strict", replay(cycles)), ("many", run_multi(cycles, "many"))]:
        summary[method] = dict(policy_rows=len(policies), statuses=dict(Counter(r["status"] for r in rows)),
                               **compare_methods(rows))
        for r in rows:
            if r["issue"]:
                valuation = daily.get((r["site"], r["moon"], r["target"], r["calendar_night"]))
                key = ("missing", "survey_no", "survey_yes")[0 if valuation is None else 1 + int(valuation)]
                field = "calendar_point_" + key
                summary[method][field] = summary[method].get(field, 0) + 1
    return summary, firsts


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--utila", type=Path, default=ROOT / ".cache" / "utila.csv")
    cli.add_argument("--verify-pdfs", type=Path, metavar="DIRECTORY", help="Check every transcribed status against the original PDF column")
    cli.add_argument("--out", type=Path, default=ROOT / "results/field_effort")
    args = cli.parse_args()
    fl, hn = florida(args.verify_pdfs), utila(args.utila)
    field = [r for r in fl if r.origin != "nursery"]
    dlab = NAMES["DLAB"]
    samples = dict(florida_night=[r for r in field if r.species != dlab],
                   florida_wild_night=[r for r in field if r.origin == "wild" and r.species != dlab],
                   florida_including_net_records=field,
                   utila_night=[r for r in hn if r.species != dlab], utila_including_daytime=hn)
    audits = dict(florida_table_rows=len(fl), florida_table_outcomes=dict(Counter(str(r.observed) for r in fl)),
                  utila_table_rows=len(hn), utila_table_outcomes=dict(Counter(str(r.observed) for r in hn)))
    for name, sample in samples.items():
        audits[name], rows = analyze(sample)
        if name.startswith("florida_"):
            write_csv(args.out / (name + "_firsts.csv"), rows)
    write_json(args.out / "summary.json", audits)
    for name in samples:
        a = audits[name]
        print(name, a["target_firsts"], a["same_reef_at_least_1"], a["any_reef_at_least_1"],
              a["strict"]["advance"], a["many"]["advance"])


if __name__ == "__main__":
    main()
