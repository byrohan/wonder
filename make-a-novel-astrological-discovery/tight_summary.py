"""Join year fragments, compare the two candidate screens and rank sampled events."""

import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path


def key(event):
    return tuple(event['bodies']), event['first_tt'], event['last_tt']


def join_fragments(events):
    result = []
    for event in sorted(events, key=key):
        if result and result[-1]['bodies'] == event['bodies']:
            last = datetime.fromisoformat(result[-1]['last_tt'])
            if datetime.fromisoformat(event['first_tt']) == last + timedelta(seconds=1):
                prev = result[-1]
                prev['last_tt'] = event['last_tt']
                prev['sampled_seconds'] += event['sampled_seconds']
                if event['worst_side_degrees'] < prev['worst_side_degrees']:
                    for k in ['best_tt', 'worst_side_degrees', 'longitudes']:
                        prev[k] = event[k]
                continue
        result.append(dict(event))
    return sorted(result, key=lambda event: event['worst_side_degrees'])


def collect(fine, cusps, start, stop):
    all_jpl, all_moshier = [], []
    examined = dict(five_minute_candidate_seconds=0, independent_hourly_candidate_minutes=0,
                    independently_matched_second_grid_samples=0)
    for year in range(start, stop):
        eng = 'de441' if year < 1900 else 'de440s'
        j = json.loads((fine / f'{eng}-margin0.5-{year:04d}.json').read_text())
        c = json.loads((cusps / f'{eng}-hourpad2-{year:04d}.json').read_text())
        m = json.loads((fine / f'moshier-margin0.5-{year:04d}.json').read_text())
        if sorted(map(key, j['events'])) != sorted(map(key, c['events'])):
            raise ValueError(f'The second-grid membership intervals differ in {year}.')
        for e1, e2 in zip(sorted(j['events'], key=key), sorted(c['events'], key=key)):
            if abs(e1['worst_side_degrees'] - e2['worst_side_degrees']) > 1e-8:
                raise ValueError(f'Different minima in {year}.')
        examined['five_minute_candidate_seconds'] += j['candidate_triple_seconds']
        examined['independent_hourly_candidate_minutes'] += c['candidate_triple_minutes']
        examined['independently_matched_second_grid_samples'] += sum(e['sampled_seconds'] for e in j['events'])
        all_jpl.extend(j['events'])
        all_moshier.extend(m['events'])
    jpl, moshier = join_fragments(all_jpl), join_fragments(all_moshier)
    def overlaps(a, b):
        return (a['bodies'] == b['bodies'] and a['first_tt'] <= b['last_tt'] and b['first_tt'] <= a['last_tt'])
    return dict(first_year=start, stop_year_exclusive=stop, threshold_degrees=.5, **examined,
                jpl_event_count=len(jpl), moshier_event_count=len(moshier),
                jpl_events_overlapping_moshier=sum(any(overlaps(a,b) for b in moshier) for a in jpl),
                moshier_events_overlapping_jpl=sum(any(overlaps(b,a) for a in jpl) for b in moshier),
                jpl_events_best_first=jpl, moshier_events_best_first=moshier)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('fine', type=Path)
    p.add_argument('cusps', type=Path)
    p.add_argument('--first', type=int, default=100)
    p.add_argument('--stop', type=int, default=2100)
    a = p.parse_args()
    print(json.dumps(collect(a.fine, a.cusps, a.first, a.stop), indent=2))
