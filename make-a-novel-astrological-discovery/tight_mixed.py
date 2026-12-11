"""Refine candidate mixed-element alignments below half a degree on a one-second grid."""

import argparse
from datetime import datetime, timedelta
import json
import os
from pathlib import Path

import numpy as np

from catalog import STEP, record_path
from census import TRIPLES, errors_by_pairs, mixed_labels
from sky import JplSky, NAMES, moshier, noon_jd

LIMIT = .5
SECONDS = STEP * 60


def find_in_year(records, year, compute, margin):
    pts = records['lon']
    cusp_dist = np.abs((pts + 15) % 30 - 15)
    possible = ((cusp_dist.max(axis=1) <= LIMIT + margin) &
                (errors_by_pairs(pts) <= LIMIT + 2 * margin))
    slots = records[possible]
    day0 = noon_jd(year) - .5
    origin = datetime(year, 1, 1)
    events = []
    max_move = 0.
    for k in np.unique(slots['triple']):
        ticks = np.sort(slots['tick'][slots['triple'] == k].astype(np.int64))
        ids = TRIPLES[k]
        fine_times, fine_errors, fine_positions = [], [], []
        for start in range(0, len(ticks), 32):
            sec = ticks[start:start + 32, None] * SECONDS + np.arange(SECONDS)[None, :]
            lon = compute(day0 + sec.ravel() / 86400)[:, ids]
            cube = lon.reshape(-1, SECONDS, 3)
            max_move = max(max_move, float(np.abs((cube - cube[:, :1] + 180) % 360 - 180).max()))
            err = errors_by_pairs(lon)
            hit = (err <= LIMIT) & mixed_labels(lon)
            fine_times.append(sec.ravel()[hit])
            fine_errors.append(err[hit])
            fine_positions.append(lon[hit])
        t, err, positions = map(np.concatenate, (fine_times, fine_errors, fine_positions))
        if not len(t):
            continue
        first = np.r_[0, np.flatnonzero(np.diff(t) != 1) + 1]
        for left, right in zip(first, np.r_[first[1:], len(t)]):
            i = left + np.argmin(err[left:right])
            def stamp(s):
                return (origin + timedelta(seconds=int(s))).isoformat()
            events.append(dict(bodies=[NAMES[b] for b in ids], first_tt=stamp(t[left]), last_tt=stamp(t[right - 1]),
                               sampled_seconds=int(right - left), best_tt=stamp(t[i]),
                               worst_side_degrees=float(err[i]), longitudes=positions[i].tolist()))
    if max_move > margin:
        raise ValueError(f'Observed {max_move} degrees of motion exceeds the screening allowance {margin}.')
    return dict(year=year, five_minute_candidates=len(slots), candidate_triple_seconds=SECONDS * len(slots),
                maximum_screened_body_move_degrees=max_move, events=events)


def run(a):
    if not 0 < a.margin or LIMIT + 2 * a.margin >= 8:
        raise ValueError('Use a positive margin with LIMIT + 2*margin < 8 degrees.')
    folder = Path(a.output)
    folder.mkdir(parents=True, exist_ok=True)
    if a.engine != 'moshier' and not a.kernel:
        raise ValueError('Supply the JPL kernel.')
    compute = moshier if a.engine == 'moshier' else JplSky(a.kernel, engine=a.engine).positions
    for year in range(a.first, a.stop):
        target = folder / f'{a.engine}-margin{a.margin:g}-{year:04d}.json'
        if target.exists():
            continue
        records = np.load(record_path(a.catalog, a.engine, year), allow_pickle=False)
        result = find_in_year(records, year, compute, a.margin)
        temp = target.with_suffix(f'.{os.getpid()}.tmp')
        temp.write_text(json.dumps(result, indent=2))
        temp.replace(target)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('catalog')
    p.add_argument('output')
    p.add_argument('first', type=int)
    p.add_argument('stop', type=int)
    p.add_argument('--engine', required=True, choices=['de441', 'de440s', 'moshier'])
    p.add_argument('--kernel')
    p.add_argument('--margin', type=float, default=.5)
    run(p.parse_args())
