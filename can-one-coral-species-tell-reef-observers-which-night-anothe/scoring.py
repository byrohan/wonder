"""Scoring and descriptive uncertainty. A missing target never counts as a false alarm."""
from __future__ import annotations

import csv
import json
import random
from collections import Counter, defaultdict
from math import ceil
from pathlib import Path
from statistics import mean, median

from replay import DAY, LAST_PHASE

METHODS = ('calendar', 'cue')


def write_csv(path, rows, keys=None):
    rows = list(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=keys or (list(rows[0]) if rows else []), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + '\n')


def fraction(num, den):
    return num / den if den else None


def mae(row, method, outcome='target_first'):
    return abs((row[outcome] - row[method + '_night']).days)


def compare_methods(rows):
    eligible = [r for r in rows if r['target_first']]
    paired = [r for r in rows if r['status'] == 'advance']
    out = dict(targets=len(eligible), issues=sum(r['issue'] is not None for r in rows),
               advance=len(paired), notice_fraction=fraction(len(paired), len(eligible)),
               unverifiable_issues=sum(r['status'] == 'issued_target_unrecorded' for r in rows))
    if not paired:
        return out
    errors = {}
    for m in METHODS:
        errors[m] = [mae(r, m) for r in paired]
        out[m + '_mae'] = mean(errors[m])
        out[m + '_window_coverage'] = mean(r[m + '_lo'] <= r['target_first'] <= r[m + '_hi'] for r in paired)
        out[m + '_window_mean_nights'] = mean((r[m + '_hi'] - r[m + '_lo']).days + 1 for r in paired)
    differences = [a - b for a, b in zip(errors['cue'], errors['calendar'])]
    out.update(delta_mae=mean(differences), cue_wins=sum(d < 0 for d in differences),
               ties=differences.count(0), calendar_wins=sum(d > 0 for d in differences),
               median_lead=median((r['target_first'] - r['issue']).days for r in paired))
    return out


def bootstrap(rows, cluster, seed=94137, repetitions=10000):
    """Percentile paired cluster resampling; descriptive with few blocks."""
    blocks = defaultdict(list)
    for r in rows:
        if r['status'] == 'advance':
            blocks[cluster(r)].append(mae(r, 'cue') - mae(r, 'calendar'))
    summaries = [(sum(v), len(v)) for _, v in sorted(blocks.items())]
    if len(summaries) < 2:
        return dict(scored_clusters=len(summaries), delta_lo=None, delta_hi=None)
    rng = random.Random(seed)
    estimates = []
    for _ in range(repetitions):
        sample = rng.choices(summaries, k=len(summaries))
        estimates.append(sum(s for s, _ in sample) / sum(n for _, n in sample))
    estimates.sort()
    return dict(scored_clusters=len(summaries), delta_lo=estimates[ceil(.025 * repetitions) - 1],
                delta_hi=estimates[ceil(.975 * repetitions) - 1])


def width_curve(rows):
    paired = [r for r in rows if r['status'] == 'advance']
    curve, matched = [], []
    if not paired:
        return curve, matched
    for method in METHODS:
        ladder = []
        for radius in range(-1, 30):
            hits, slots = 0, 0
            for r in paired:
                center = r[method + '_night']
                lo = max(r['issue'] + DAY, center - radius * DAY)
                hi = min(r['moon'] + LAST_PHASE * DAY, center + radius * DAY)
                hits += lo <= r['target_first'] <= hi
                slots += max(0, (hi - lo).days + 1)
            entry = dict(method=method, radius=radius, covered=hits, total=len(paired),
                         coverage=hits / len(paired), mean_nights=slots / len(paired))
            ladder.append(entry)
            curve.append(entry)
        for q in (.5, .8, .9):
            # Use adjacent nested radius policies. Interpolate at an identical
            # *achieved* coverage for each method. This diagnostic uses test outcomes.
            i = next(i for i, c in enumerate(ladder) if c['coverage'] >= q)
            a, b = ladder[i - 1], ladder[i]
            mix = (q - a['coverage']) / (b['coverage'] - a['coverage'])
            matched.append(dict(method=method, coverage=q, radius_small=a['radius'],
                                radius_large=b['radius'], coverage_small=a['coverage'],
                                coverage_large=b['coverage'], probability_large=mix,
                                mean_nights=a['mean_nights'] + mix * (b['mean_nights'] - a['mean_nights'])))
    return curve, matched


def summarize(cycles, policies, ledger, dest):
    dest = Path(dest)
    write_csv(dest / 'policies.csv', policies)
    write_csv(dest / 'forecasts.csv', ledger)
    counts = Counter(r['status'] for r in ledger)
    all_firsts = sum(len(c.dates) for c in cycles)
    overview = dict(all_recorded_subsite_species_cycles=all_firsts,
                    all_distinct_species_nights=sum(len(v) for c in cycles for v in c.dates.values()),
                    cycles=len(cycles), subsites=len({c.site.id for c in cycles}),
                    seasons_with_observations=len({(c.site.id, c.season) for c in cycles}),
                    policy_subsite_seasons=len({(r['site_id'], r['season']) for r in policies}),
                    policy_target_seasons=len(policies), statuses=dict(counts),
                    unique_pairs_scored=len({(r['site_id'], r['cue'], r['target']) for r in ledger if r['status'] == 'advance'}),
                    all_firsts_notice_fraction=fraction(counts['advance'], all_firsts),
                    **compare_methods(ledger))
    for name, key in [
        ('site_cluster', lambda r: (r['country'], r['site'])),
        ('site_season_cluster', lambda r: (r['country'], r['site'], r['season'])),
        ('subsite_season_cluster', lambda r: (r['site_id'], r['season'])),
    ]:
        overview[name] = bootstrap(ledger, key)
    write_json(dest / 'summary.json', overview)
    curve, matched = width_curve(ledger)
    write_csv(dest / 'width_curve.csv', curve, ['method','radius','covered','total','coverage','mean_nights'])
    write_csv(dest / 'matched_width.csv', matched, ['method','coverage','radius_small','radius_large',
                                                    'coverage_small','coverage_large','probability_large','mean_nights'])

    by_site, by_season = defaultdict(list), defaultdict(list)
    for r in ledger:
        key = r['country'], r['site']
        by_site[key].append(r)
        by_season[r['site_id'], r['season']].append(r)
    sites = []
    for (country, site), rs in sorted(by_site.items()):
        sites.append(dict(country=country, site=site, **compare_methods(rs),
                          **bootstrap(rs, lambda r: r['season'])))
    keys = list(dict.fromkeys(k for r in sites for k in r))
    write_csv(dest / 'by_site.csv', sites, keys)
    seasons = []
    for (subsite_id, season), rs in sorted(by_season.items()):
        r = rs[0]
        seasons.append(dict(site_id=subsite_id, country=r['country'], site=r['site'], subsite=r['subsite'],
                            season=season, eligible_targets=len({x['target'] for x in rs}),
                            **compare_methods(rs)))
    keys = list(dict.fromkeys(k for r in seasons for k in r))
    write_csv(dest / 'by_subsite_season.csv', seasons, keys)
    return overview
