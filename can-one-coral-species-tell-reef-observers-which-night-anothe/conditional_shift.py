"""Test if a cue's phase anomaly adds skill to an otherwise identical lunar forecast."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import groupby
from math import log2
from pathlib import Path
from statistics import mean

from opportunities import decompose
from replay import DAY, LAST_PHASE, make_cycles, select_pairs
from scoring import bootstrap, compare_methods, width_curve, write_csv, write_json
from source_data import ROOT, load_observations

PHASES = tuple(range(-15, LAST_PHASE + 1))


@dataclass(frozen=True)
class Past:
    year: int
    month: int
    target: int
    cue: int | None = None


def history(cycles):
    targets, joint = defaultdict(list), defaultdict(list)
    for c in cycles:
        phases = {s: (d[0] - c.moon).days for s, d in c.dates.items()}
        for t, phase in phases.items():
            targets[t].append(Past(c.season, c.moon.month, phase))
            for s, cue in phases.items():
                if s != t:
                    joint[t, s].append(Past(c.season, c.moon.month, phase, cue))
    ranks = {}
    for (t, s), rows in joint.items():
        lead = [r for r in rows if r.cue < r.target]
        years = len({r.year for r in rows})
        if years >= 2 and lead:
            ranks[t, s] = (-len({r.year for r in lead}), -years, -len(lead) / len(rows), s)
    return targets, joint, ranks


def weights(records, month):
    years = Counter(r.year for r in records)
    w = []
    for r in records:
        dist = abs(month - r.month)
        seasonality = 1 / (1 + (min(dist, 12 - dist) / 2) ** 2)
        w.append(seasonality / years[r.year])
    return w


def smooth(centers, weights_):
    # Compute each historical component on the same finite full-cycle support.
    # Normalize components before pooling so edge phases retain equal mass.
    result = [0.] * len(PHASES)
    for mu, w in zip(centers, weights_, strict=True):
        curve = [2 ** -abs(y - mu) for y in PHASES]
        z = sum(curve)
        for i, v in enumerate(curve):
            result[i] += w * v / z
    return [p / sum(weights_) for p in result]


def slope(joint, w):
    sw = sum(w)
    mean_c = sum(a*r.cue for a,r in zip(w,joint)) / sw
    mean_t = sum(a*r.target for a,r in zip(w,joint)) / sw
    cov = sum(a*(r.cue - mean_c)*(r.target - mean_t) for a,r in zip(w,joint))
    var = sum(a*(r.cue - mean_c)**2 for a,r in zip(w,joint))
    # Ridge strength fixed before evaluation. Unit here is one phase-day squared
    # with one unit of historical season weight.
    return min(1., max(0., cov / (var + 4.)))


def distribution_forecasts(target, joint, moon, issue):
    current = (issue-moon).days
    assert current < LAST_PHASE
    wt, wj = weights(target, moon.month), weights(joint, moon.month)
    all_pdf = smooth([r.target for r in target], wt)
    beta = slope(joint, wj)
    ny = len({r.year for r in joint})
    alpha = ny / (ny + 4)
    fields = dict(beta=beta, paired_weight=alpha, joint_seasons=ny, joint_cycles=len(joint))
    distributions = {}
    for method, b in [('calendar', 0.), ('cue', beta), ('unit_shift', 1.)]:
        joint_pdf = smooth([r.target + b*(current-r.cue) for r in joint], wj)
        pdf = [(1-alpha)*a + alpha*j if d>current else 0.
               for d,a,j in zip(PHASES, all_pdf, joint_pdf, strict=True)]
        z = sum(pdf)
        pdf = [p/z for p in pdf]
        distributions[method] = pdf
        for suffix, q in [('lo', .1), ('night', .5), ('hi', .9)]:
            cumulative = 0.
            for phase, probability in zip(PHASES, pdf):
                cumulative += probability
                if cumulative >= q:
                    fields[method+'_'+suffix] = moon + phase*DAY
                    break
    return fields, distributions


def run(cycles, roster, first_test=None, freeze_by=None):
    output, policies = [], []
    for site, series in groupby(sorted(cycles, key=lambda c: (c.site, c.moon)), key=lambda c: c.site):
        series = list(series)
        for year, test in groupby(series, key=lambda c: c.season):
            if first_test is not None and year < first_test:
                continue
            freeze = site.season_start(year) - 15*DAY
            if freeze_by:
                freeze = min(freeze, freeze_by)
            past = [c for c in series if c.moon + LAST_PHASE*DAY < freeze]
            targets, joint, ranks = history(past)
            cues = defaultdict(list)
            if roster == 'one':
                for t,h in select_pairs(past).items():
                    cues[t].append(h.cue)
            elif roster == 'many':
                for t,s in ranks:
                    cues[t].append(s)
            else:
                raise ValueError(roster)
            for t in cues:
                cues[t].sort(key=lambda s: ranks[t,s])
            common = dict(site_id=site.id, country=site.country, site=site.site, subsite=site.subsite,
                          season=year, freeze_date=freeze)
            for t, available in sorted(cues.items()):
                for i, s in enumerate(available, start=1):
                    policies.append(dict(**common, target=t, cue=s, tie_priority=i,
                                         joint_cycles=len(joint[t,s]),
                                         joint_seasons=len({v.year for v in joint[t,s]})))
            for c in test:
                nightly = defaultdict(set)
                for species, dates in c.dates.items():
                    for d in dates:
                        nightly[d].add(species)
                seen, issued = set(), {}
                for d, today in sorted(nightly.items()):
                    seen.update(today)
                    for t, available in cues.items():
                        if t in seen or t in issued or (d - c.moon).days >= LAST_PHASE:
                            continue
                        s = next((s for s in available if s in today), None)
                        if s:
                            fields, pdfs = distribution_forecasts(targets[t], joint[t,s], c.moon, d)
                            issued[t] = s, d, fields, pdfs
                for t, available in sorted(cues.items()):
                    true = c.dates.get(t, (None,))[0]
                    row = dict(**common, moon=c.moon, target=t, candidate_cues=len(available),
                               target_first=true, issue=None, cue=None)
                    if t in issued:
                        s, row['issue'], fields, pdfs = issued[t]
                        row['cue'] = s
                        row.update(fields)
                        row['status'] = 'advance' if true else 'issued_target_unrecorded'
                        if true:
                            assert row['issue'] < true
                            for m,pdf in pdfs.items():
                                row[m+'_logloss_bits'] = -log2(pdf[PHASES.index((true-c.moon).days)])
                    else:
                        cue_dates = [c.dates[s][0] for s in available if s in c.dates]
                        if not true:
                            row['status'] = 'neither_recorded' if not cue_dates else 'horizon_closed'
                        elif not cue_dates:
                            row['status'] = 'cue_unrecorded'
                        else:
                            row['status'] = 'same_night' if min(cue_dates)==true else 'target_before_cue'
                    output.append(row)
    return policies, output


def save(dest, policies, rows):
    write_csv(dest/'policies.csv', policies)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    write_csv(dest/'forecasts.csv', rows, keys)
    paired = [r for r in rows if r['status']=='advance']
    summary = dict(**compare_methods(rows), statuses=dict(Counter(r['status'] for r in rows)),
                   site_uncertainty=bootstrap(rows, lambda r:(r['country'],r['site'])),
                   season_uncertainty=bootstrap(rows, lambda r:(r['country'],r['site'],r['season'])))
    if paired:
        summary['tomorrow_mae'] = mean((r['target_first']-r['issue']).days-1 for r in paired)
        summary['unit_shift_mae'] = mean(abs((r['target_first']-r['unit_shift_night']).days) for r in paired)
        for m in ('calendar','cue','unit_shift'):
            summary[m+'_mean_logloss_bits'] = mean(r[m+'_logloss_bits'] for r in paired)
        summary['same_point_fitted_vs_zero_slope'] = sum(r['cue_night']==r['calendar_night'] for r in paired)
        summary['zero_fitted_slope'] = sum(r['beta']==0 for r in paired)
    write_json(dest/'summary.json', summary)
    _, matched = width_curve(rows)
    write_csv(dest/'matched_width.csv', matched,
              ['method','coverage','radius_small','radius_large','coverage_small','coverage_large','probability_large','mean_nights'])
    sites = defaultdict(list)
    for r in rows:
        sites[r['country'],r['site']].append(r)
    bysite = [dict(country=k[0],site=k[1],**compare_methods(v),**bootstrap(v,lambda r:r['season']))
              for k,v in sorted(sites.items())]
    keys = list(dict.fromkeys(k for r in bysite for k in r))
    write_csv(dest/'sites.csv', bysite, keys)
    return summary


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source', type=Path)
    cli.add_argument('--out', type=Path, default=ROOT/'results'/'shift')
    args = cli.parse_args()
    obs, *_ = load_observations(args.source)
    csd = make_cycles(r for r in obs if r.confirmed_release)
    from maldives import FREEZE, load
    mal, *_ = load(args.source)
    datasets = [('csd', csd, None, None), ('landaa', make_cycles(mal), 2024, FREEZE)]
    for label, cycles, test, freeze in datasets:
        ledgers = {}
        for roster in ('one','many'):
            policies, rows = run(cycles, roster, test, freeze)
            ledgers[roster] = rows
            stats = save(args.out / f'{label}_{roster}', policies, rows)
            print(label, roster, stats['advance'], '/', stats['targets'], 'delta MAE', stats.get('delta_mae'))

        test_cycles = [c for c in cycles if test is None or c.season >= test]
        decompose(test_cycles, ledgers['one'], ledgers['many'], args.out / (label + '_reach'))

if __name__ == '__main__':
    main()
