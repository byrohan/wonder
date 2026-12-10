"""Time-ordered forecast-window calibration and staffing costs on shared reef visits."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import log2
from pathlib import Path
from statistics import mean

from conditional_shift import PHASES, history, run, smooth, weights
from replay import DAY, LAST_PHASE, make_cycles
from scoring import write_csv, write_json
from source_data import ROOT, load_observations

METHODS = ("target_only", "calendar", "cue")


def add_target_calendar(cycles, rows):
    """Score the same trigger dates with a calendar blind to which cue was seen."""
    target_samples = {}
    by_site = defaultdict(list)
    for cycle in cycles:
        by_site[cycle.site.id].append(cycle)
    for row in rows:
        if not row["issue"]:
            continue
        site, freeze, target = row["site_id"], row["freeze_date"], row["target"]
        if (site, freeze) not in target_samples:
            past = [c for c in by_site[site] if c.moon + LAST_PHASE*DAY < freeze]
            target_samples[site, freeze] = history(past)[0]
        sample = target_samples[site, freeze][target]
        pdf = smooth([r.target for r in sample], weights(sample, row["moon"].month))
        current = (row["issue"] - row["moon"]).days
        remaining = [(d, p) for d, p in zip(PHASES, pdf, strict=True) if d > current]
        z = sum(p for _, p in remaining)
        cdf = 0.
        for phase, p in remaining:
            cdf += p / z
            for field, quantile in (("lo", .1), ("night", .5), ("hi", .9)):
                if cdf >= quantile:
                    row.setdefault("target_only_" + field, row["moon"] + phase*DAY)
            if row["target_first"] == row["moon"] + phase*DAY:
                row["target_only_logloss_bits"] = -log2(p / z)


def visit(row):
    return row["site_id"], row["issue"]


def calibration_data(rows, site, freeze):
    prior = [r for r in rows if r["status"] == "advance" and r["moon"] + LAST_PHASE*DAY < freeze]
    local = [r for r in prior if r["site_id"] == site]
    for kind, sample in (("subsite", local), ("pooled", prior)):
        if len({visit(r) for r in sample}) >= 4:
            return kind, sample
    return "published_quantiles", []


def radius(sample, method):
    # A visit with ten target records receives the same total weight as one with one.
    counts = Counter(visit(r) for r in sample)
    threshold = Fraction(4, 5) * (len(counts) + 1)
    assert len(counts) >= 4
    masses = defaultdict(Fraction)
    for r in sample:
        error = abs((r[method + "_night"] - r["target_first"]).days)
        masses[error] += Fraction(1, counts[visit(r)])
    cumulative = Fraction()
    for error, mass in sorted(masses.items()):
        cumulative += mass
        if cumulative >= threshold:
            return error
    raise AssertionError("Calibration rank is beyond observed support")


def plans_for(rows):
    fits, out = {}, []
    for row in rows:
        if not row["issue"]:
            continue
        site, freeze = row["site_id"], row["freeze_date"]
        if (site, freeze) not in fits:
            kind, past = calibration_data(rows, site, freeze)
            revision = dict(source=kind, old_visits=len({visit(r) for r in past}), old_targets=len(past),
                            max_old_cycle_end=max((r["moon"]+LAST_PHASE*DAY for r in past), default=None))
            for method in METHODS:
                revision[method] = radius(past, method) if past else None
            fits[site, freeze] = revision
        fit = fits[site, freeze]
        first, last = row["issue"] + DAY, row["moon"] + LAST_PHASE*DAY
        base = {k: row[k] for k in ("site_id", "country", "site", "subsite", "season", "freeze_date",
                                     "moon", "target", "cue", "issue", "target_first", "status")}
        for method in METHODS:
            pred = row[method + "_night"]
            raw = row[method + "_lo"], row[method + "_hi"]
            r = fit[method]
            adjusted = (max(first, pred-r*DAY), min(last, pred+r*DAY)) if r is not None else raw
            for label, (lo, hi) in (("raw", raw), ("calibrated", adjusted)):
                assert first <= lo <= hi <= last
                out.append(dict(**base, method=method, window=label, point=pred, lo=lo, hi=hi,
                                radius=r if label == "calibrated" else None,
                                calibration=fit["source"] if label == "calibrated" else "",
                                past_visits=fit["old_visits"] if label == "calibrated" else None,
                                past_targets=fit["old_targets"] if label == "calibrated" else None,
                                max_old_cycle_end=fit["max_old_cycle_end"] if label == "calibrated" else None))
        for nights in (1, 2, 3):
            out.append(dict(**base, method="next", window=str(nights), point=first, lo=first,
                            hi=min(last, first+(nights-1)*DAY), radius=None, calibration="",
                            past_visits=None, past_targets=None, max_old_cycle_end=None))
    return out


def scores(rows, plans):
    eligible = [r for r in rows if r["target_first"]]
    cluster = defaultdict(list)
    for p in plans:
        cluster[p["method"], p["window"]].append(p)
    summary, reef_nights = [], []
    for (method, window), group in cluster.items():
        recovered = [r for r in group if r["target_first"]]
        covered = sum(r["lo"] <= r["target_first"] <= r["hi"] for r in recovered)
        nights = defaultdict(set)
        for p in group:
            for step in range((p["hi"] - p["lo"]).days + 1):
                night = p["lo"] + step*DAY
                nights[p["site_id"], p["moon"], night].add(p["target"])
        opportunistic = [r for r in eligible if (r["site_id"], r["moon"], r["target_first"]) in nights]
        hits = {(r["site_id"], r["moon"], r["target_first"]) for r in opportunistic}
        # When a species had any assigned watch, the day union can only increase coverage.
        assert covered <= len(opportunistic)
        for (site, moon, d), species in sorted(nights.items()):
            reef_nights.append(dict(method=method, window=window, site_id=site, moon=moon, night=d,
                                    targeted_species=len(species), any_eligible_first=int((site,moon,d) in hits)))
        visits = defaultdict(list)
        for r in recovered:
            visits[visit(r)].append(r)
        visit_coverage = mean(mean(r["lo"] <= r["target_first"] <= r["hi"] for r in rs) for rs in visits.values())
        summary.append(dict(method=method, window=window, issues=len(group), eligible_targets=len(eligible),
                            paired=len(recovered), paired_hits=covered, paired_coverage=covered/len(recovered),
                            equal_visit_coverage=visit_coverage,
                            paired_mean_width=mean((r["hi"]-r["lo"]).days+1 for r in recovered),
                            issued_species_nights=sum((r["hi"]-r["lo"]).days+1 for r in group),
                            distinct_planned_reef_nights=len(nights), planned_nights_with_eligible_first=len(hits),
                            eligible_firsts_on_any_planned_reef_night=len(opportunistic)))
    return summary, reef_nights


def run_study(cycles, out):
    _, rows = run(cycles, "many")
    add_target_calendar(cycles, rows)
    paired = [r for r in rows if r["status"] == "advance"]
    points = {}
    for m in METHODS:
        points[m] = dict(mae=mean(abs((r["target_first"]-r[m+"_night"]).days) for r in paired),
                         logloss_bits=mean(r[m+"_logloss_bits"] for r in paired))
    for a, b in (("target_only", "calendar"), ("calendar", "cue"), ("target_only", "cue")):
        diffs = [abs((r[b+"_night"]-r["target_first"]).days) - abs((r[a+"_night"]-r["target_first"]).days)
                 for r in paired]
        points[a+"_to_"+b] = dict(better=sum(x<0 for x in diffs), worse=sum(x>0 for x in diffs),
                                    ties=diffs.count(0), dated_point_changes=sum(r[a+"_night"]!=r[b+"_night"] for r in paired),
                                    summed_change=sum(diffs))
    plans = plans_for(rows)
    summary, reef_nights = scores(rows, plans)
    calibrated = [p for p in plans if p["method"] == "target_only" and p["window"] == "calibrated"]
    points["calibration_sources_all_issues"] = dict(Counter(p["calibration"] for p in calibrated))
    points["calibration_sources_paired"] = dict(Counter(p["calibration"] for p in calibrated if p["target_first"]))
    write_json(out / "point_comparisons.json", points)
    write_csv(out / "workload.csv", summary)
    write_csv(out / "issued_windows.csv", plans)
    write_csv(out / "scheduled_reef_nights.csv", reef_nights)
    sites = []
    for site in sorted({r["site"] for r in paired}):
        local = [p for p in plans if p["site"] == site]
        summary, _ = scores([r for r in rows if r["site"] == site], local)
        sites.extend(dict(site=site, **s) for s in summary)
    write_csv(out / "by_site.csv", sites)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path)
    cli.add_argument("--out", type=Path, default=ROOT / "results/watches")
    args = cli.parse_args()
    raw, _, _ = load_observations(args.source)
    run_study(make_cycles([r for r in raw if r.confirmed_release]), args.out)


if __name__ == "__main__":
    main()
