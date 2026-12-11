"""Independent second-grid search by simultaneous proximity to three zodiac cusps."""

import argparse
from datetime import datetime, timedelta
import json
import os
from pathlib import Path

import numpy as np

from census import TRIPLES
from sky import JplSky, NAMES, moshier, noon_jd

LIMIT = .5


def geometry(lon):
    # Express each longitude as its nearest cusp (0..11) plus a signed residual.
    unwrapped = np.floor((lon + 15) / 30)
    return unwrapped.astype(int) % 12, lon - 30 * unwrapped


def in_three_sectors(cusp):
    a, b, c = cusp.T
    return (((a - b) % 4 == 0) & ((a - c) % 4 == 0) &
            (a != b) & (a != c) & (b != c))


def search_year(year, compute, padding):
    start = noon_jd(year) - .5
    start_dt = datetime(year, 1, 1)
    hours = 24 * (noon_jd(year + 1) - noon_jd(year))
    hourly = compute(start + np.arange(hours) / 24)
    cusps, residuals = geometry(hourly)
    counts = dict(candidate_triple_hours=0, candidate_triple_minutes=0)
    events = []
    for ids in TRIPLES:
        close = np.max(np.abs(residuals[:, ids]), axis=1) <= LIMIT + padding
        candidate_hours = np.flatnonzero(close & in_three_sectors(cusps[:, ids]))
        if not len(candidate_hours):
            continue
        counts['candidate_triple_hours'] += len(candidate_hours)
        minutes = (candidate_hours[:, None] * 60 + np.arange(60)).ravel()
        min_cusp, min_r = geometry(compute(start + minutes / 1440)[:, ids])
        # Between an initial minute sample and any contained second, a body can
        # move by padding/60 under the same assumed speed bound as the hour screen.
        pad_min = padding / 60
        near = ((min_r.max(axis=1) >= -pad_min) & (min_r.min(axis=1) <= pad_min) &
                (np.ptp(min_r, axis=1) <= LIMIT + 2 * pad_min) &
                (np.abs(min_r).max(axis=1) <= LIMIT + pad_min))
        selected = minutes[in_three_sectors(min_cusp) & near]
        counts['candidate_triple_minutes'] += len(selected)
        if not len(selected):
            continue
        seconds = (selected[:, None] * 60 + np.arange(60)).ravel()
        lon = compute(start + seconds / 86400)[:, ids]
        final_cusp, r = geometry(lon)
        size = np.ptp(r, axis=1)
        mixed = (r.min(axis=1) < 0) & (r.max(axis=1) >= 0)
        keep = in_three_sectors(final_cusp) & mixed & (size <= LIMIT)
        times = seconds[keep]
        if not len(times):
            continue
        first = np.r_[0, np.flatnonzero(np.diff(times) != 1) + 1]
        sizes, coords = size[keep], lon[keep]
        def stamp(t):
            return (start_dt + timedelta(seconds=int(t))).isoformat()
        for a, b in zip(first, np.r_[first[1:], len(times)]):
            best = a + np.argmin(sizes[a:b])
            events.append(dict(bodies=[NAMES[j] for j in ids], first_tt=stamp(times[a]), last_tt=stamp(times[b-1]),
                               sampled_seconds=int(b-a), best_tt=stamp(times[best]),
                               worst_side_degrees=float(sizes[best]), longitudes=coords[best].tolist()))
    return dict(year=year, **counts, events=events)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output')
    p.add_argument('first', type=int)
    p.add_argument('stop', type=int)
    p.add_argument('--engine', choices=['moshier', 'de440s', 'de441'], required=True)
    p.add_argument('--kernel')
    p.add_argument('--hour-pad', type=float, default=2., help='Degrees per hour allowed when screening')
    a = p.parse_args()
    if not 0 < a.hour_pad < 15 - LIMIT:
        p.error('Use positive padding with 0.5 + padding < 15 degrees.')
    folder = Path(a.output)
    folder.mkdir(parents=True, exist_ok=True)
    compute = moshier if a.engine == 'moshier' else JplSky(a.kernel, engine=a.engine).positions
    for year in range(a.first, a.stop):
        path = folder / f'{a.engine}-hourpad{a.hour_pad:g}-{year:04d}.json'
        if path.exists():
            continue
        data = search_year(year, compute, a.hour_pad)
        temp = path.with_suffix(f'.{os.getpid()}.tmp')
        temp.write_text(json.dumps(data, indent=2))
        temp.replace(path)
        if year % 100 == 99:
            print(f'Finished through {year}', flush=True)
