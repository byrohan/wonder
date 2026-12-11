"""Measure phase sensitivity, sampled episodes and shared-origin effects on a fine grid."""

import argparse
import json
from pathlib import Path

import numpy as np

from catalog import STEP, record_path
from census import TRIPLES, errors_by_pairs, mixed_labels
from origins import describe, profile
from sky import noon_jd

PER_DAY = 1440 // STEP


def read_span(directory, engine, start, stop):
    blocks = []
    for year in range(start, stop):
        values = np.load(record_path(directory, engine, year), allow_pickle=False)
        values['tick'] += (noon_jd(year) - noon_jd(start)) * PER_DAY
        blocks.append(values)
    return np.concatenate(blocks)


def episodes(ticks, which):
    """Return inclusive starts and exclusive stops, never joining unlike triples."""
    keys = np.lexsort((ticks, which))
    ticks, which = ticks[keys], which[keys]
    if len(ticks) == 0:
        return ticks.copy(), ticks.copy()
    starts = np.r_[True, (np.diff(ticks) != 1) | (which[1:] != which[:-1])]
    indices = np.flatnonzero(starts)
    return ticks[indices], ticks[np.r_[indices[1:] - 1, len(ticks) - 1]] + 1


def summarize_episodes(ticks, which):
    start, stop = episodes(ticks, which)
    length = stop - start
    first_noon = start + (PER_DAY // 2 - start) % PER_DAY
    return dict(count=len(start), noon_caught=int((first_noon < stop).sum()),
                under_1_hour=int((length * STEP < 60).sum()),
                duration_p50_hours=float(np.median(length) * STEP / 60) if len(length) else None,
                duration_max_hours=float(length.max() * STEP / 60) if len(length) else None)


def span_stats(records, start, stop, orb):
    errors = errors_by_pairs(records['lon'])
    ok = errors <= orb
    pts = records['lon'][ok]
    error = errors[ok]
    mixed = mixed_labels(pts)
    ticks, ids = records['tick'][ok], records['triple'][ok]
    phase = ticks % PER_DAY
    n_phase = np.bincount(phase, minlength=PER_DAY)
    m_phase = np.bincount(phase[mixed], minlength=PER_DAY)
    good = n_phase > 0
    fractions = m_phase[good] / n_phase[good]
    details = dict(start=start, stop_exclusive=stop, orb=orb, sampled_epochs=(noon_jd(stop)-noon_jd(start))*PER_DAY,
                   qualifying=len(ticks), mixed=int(mixed.sum()), epochs_with_trine=len(np.unique(ticks)),
                   mixed_fraction=float(mixed.mean()) if len(mixed) else None,
                   mean_shape_exposure=float(error.mean() / 30) if len(error) else None,
                   noon_qualifying=int(n_phase[PER_DAY // 2]), noon_mixed=int(m_phase[PER_DAY // 2]),
                   daily_phases_with_hits=int(good.sum()),
                   minimum_daily_phase_fraction=float(fractions.min()) if good.any() else None,
                   maximum_daily_phase_fraction=float(fractions.max()) if good.any() else None,
                   episodes=summarize_episodes(ticks, ids), mixed_episodes=summarize_episodes(ticks[mixed], ids[mixed]))
    # These intervals describe common zodiac origins. Each row is a single triple-time.
    residuals = np.sort(pts, axis=1) - [0., 120., 240.]
    a, b = residuals.min(axis=1), residuals.max(axis=1)
    if not np.allclose(b - a, error, rtol=0, atol=1e-10):
        raise AssertionError('Incorrect circular offsets.')
    intervals = np.column_stack((a % 30, b % 30, error))
    return details, intervals


def run(directory, engine, first, stop, orbs, compare):
    if (stop - first) % 100 or first >= stop:
        raise ValueError('Use a positive number of complete 100-year blocks.')
    output = []
    for orb in orbs:
        if not 0 < orb <= 8:
            raise ValueError('Catalog orbs must be in (0,8].')
        previous = None
        for year in range(first, stop, 100):
            records = read_span(directory, engine, year, year + 100)
            detail, intervals = span_stats(records, year, year + 100, orb)
            if len(intervals):
                edges, curves = profile([intervals])
                detail['fixed_origin_profile'] = describe(curves[0], np.diff(edges), detail['mixed'], len(intervals))
            if compare and previous is not None and len(intervals) and len(previous[1]):
                prior, prior_intervals = previous
                edges, curves = profile([prior_intervals, intervals])
                n1, n2 = len(prior_intervals), len(intervals)
                scaled = curves[1] * n1 - curves[0] * n2
                observation = detail['mixed'] * n1 - prior['mixed'] * n2
                detail['difference_from_previous_century'] = describe(scaled, np.diff(edges), observation, n1 * n2)
            if compare:
                previous = detail, intervals
            output.append(detail)
    return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('first', type=int)
    p.add_argument('stop', type=int, help='Exclusive stop year')
    p.add_argument('--engine', choices=['moshier', 'de440s', 'de441'], required=True)
    p.add_argument('--orbs', type=float, nargs='+', default=[6.])
    p.add_argument('--compare', action='store_true', help='Integrate adjacent-century contrasts at matching origins.')
    args = p.parse_args()
    print(json.dumps(run(args.directory, args.engine, args.first, args.stop, args.orbs, args.compare), indent=2))
