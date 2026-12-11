"""Summarize the 100–1899 historical control and the 1900–2099 comparison."""

import argparse
import json
from pathlib import Path

import numpy as np

from cadence import read_span, span_stats
from census import ORBS
from compare_catalogs import tally
from origins import describe, profile


def compact_century(directory, engine, start):
    data = read_span(directory, engine, start, start + 100)
    rows = []
    for w in ORBS:
        row, intervals = span_stats(data, start, start + 100, w)
        edges, curve = profile([intervals])
        p = describe(curve[0], np.diff(edges), row['mixed'], len(intervals))
        rows.append(dict(orb=w, epochs=row['sampled_epochs'], qualifying=row['qualifying'], mixed=row['mixed'],
                         mixed_fraction=row['mixed_fraction'], mean_over_origins=row['mean_shape_exposure'],
                         origin_q05=p['q05'], origin_q95=p['q95'], rank_of_tropical=p['origin_fraction_at_or_below'],
                         min_daily_phase=row['minimum_daily_phase_fraction'], max_daily_phase=row['maximum_daily_phase_fraction'],
                         episodes=row['episodes']['count'], noon_caught=row['episodes']['noon_caught']))
    return dict(start=start, stop_exclusive=start + 100, engine=engine, rows=rows)


def summarize(directory, first, stop, compare):
    centuries = []
    for year in range(first, stop, 100):
        engine = 'de441' if year < 1900 else 'de440s'
        result = compact_century(directory, engine, year)
        if compare:
            result['ephemeris_differences'] = tally(directory, (engine, 'moshier'), year, year + 100)[0]['counts']
        centuries.append(result)
    rows = [next(row for row in c['rows'] if row['orb'] == 6) for c in centuries]
    n = sum(r['qualifying'] for r in rows)
    m = sum(r['mixed'] for r in rows)
    all_summary = dict(centuries=len(rows), five_minute_epochs=sum(r['epochs'] for r in rows),
                       qualifying=n, mixed=m, mixed_fraction=m / n,
                       shape_conditioned_mean=sum(r['mean_over_origins'] * r['qualifying'] for r in rows) / n)
    old = [(c['start'], r) for c, r in zip(centuries, rows) if c['start'] < 1900]
    if old:
        fractions = np.array([r['mixed_fraction'] for _, r in old])
        low = min(old, key=lambda item: item[1]['mixed_fraction'])
        high = max(old, key=lambda item: item[1]['mixed_fraction'])
        all_summary['historical_control'] = dict(centuries=len(old), median_fraction=float(np.median(fractions)),
                                               minimum=[low[0], low[1]['mixed_fraction']],
                                               maximum=[high[0], high[1]['mixed_fraction']])
        for c, r in zip(centuries, rows):
            if c['start'] in (1900, 2000):
                c['historical_centuries_at_or_below'] = int(np.count_nonzero(fractions <= r['mixed_fraction']))
    return dict(primary_six_degrees=all_summary, century_results=centuries)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('catalog', type=Path)
    p.add_argument('--first', type=int, default=100)
    p.add_argument('--stop', type=int, default=2100)
    p.add_argument('--compare-moshier', action='store_true')
    a = p.parse_args()
    if not (100 <= a.first < a.stop <= 2100) or a.first % 100 or a.stop % 100:
        p.error('Choose aligned complete centuries within [100,2100).')
    print(json.dumps(summarize(a.catalog, a.first, a.stop, a.compare_moshier), indent=2))
