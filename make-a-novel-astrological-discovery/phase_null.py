"""Expected sampled grand-trine run counts after randomizing longitude origins."""

import argparse
from collections import defaultdict
import itertools
import json

import numpy as np

from catalog import STEP
from census import ORBS, TRIPLES, errors_by_pairs
from sample_sky import cache_path
from sky import noon_jd

INNER = (0, 2, 3)  # Sun, Mercury, Venus
ELIGIBLE = [ids for ids in TRIPLES if len(set(ids) & set(INNER)) < 2]
CADENCES = (5, 60, 360, 720, 1440)


def entry_areas(moves, orbs):
    # Sort the displacements. This expresses the three reduced edge tolerances
    # without sorting them again for every orb and epoch.
    low = moves.min(axis=1)
    high = moves.max(axis=1)
    mid = moves.sum(axis=1) - low - high
    x, y = mid - low, high - mid
    span, larger = high - low, np.maximum(x, y)
    if span.max(initial=0) >= 120 - 2 * max(orbs):
        raise ValueError('Step can bridge opposite orientation patches.')
    # For small moves the subtracted area simplifies to 2*w*span - x*y.
    if larger.max(initial=0) < min(orbs):
        return np.array([2 * w * span.sum() - x @ y for w in orbs])
    values = []
    for w in orbs:
        a, b = w - span / 2, w - larger / 2
        overlap = np.where(a > 0, 4 * a * b - np.maximum(0, w - larger) ** 2, 0)
        values.append((3 * w ** 2 - overlap).sum())
    return np.array(values)


def analyze(directory, engine, first, stop):
    # Initialize each triple with the probability it is active on the first sample.
    accum = {step: len(ELIGIBLE) * 3 * np.array(ORBS, dtype=float) ** 2 for step in CADENCES}
    previous, observed, prior_hit = {}, defaultdict(int), {}
    limits = np.zeros(3)
    for year in range(first, stop):
        lon = np.load(cache_path(directory, engine, STEP, year), mmap_mode='r', allow_pickle=False)
        for j, (a, b) in enumerate(itertools.combinations(INNER, 2)):
            gap = np.abs((lon[:, a] - lon[:, b] + 180) % 360 - 180)
            limits[j] = max(limits[j], float(gap.max()))
        for step in CADENCES:
            # Choose noon for a one-day grid. All other grids begin at midnight.
            stride = step // STEP
            offset = stride // 2 if step == 1440 else 0
            sampled = lon[offset::stride]
            positions = np.vstack([previous[step], sampled]) if step in previous else sampled
            previous[step] = sampled[-1].copy()
            movements = (np.diff(positions, axis=0) + 180) % 360 - 180
            for ids in ELIGIBLE:
                accum[step] += entry_areas(movements[:, ids], ORBS)
                errors = errors_by_pairs(sampled[:, ids])
                for orb in ORBS:
                    hit = errors <= orb
                    key = (step, ids, orb)
                    count = int((hit[1:] & ~hit[:-1]).sum()) + int(hit[0] and not prior_hit.get(key, False))
                    observed[step, orb] += count
                    prior_hit[key] = bool(hit[-1])
    # No inner pair on the actual track can reach a trine, even at the broadest orb.
    if limits.max() >= 120 - max(ORBS):
        raise AssertionError('Correlated inner-body group includes a possible trine.')
    result = []
    for step in CADENCES:
        expect = 2 * accum[step] / 360 ** 2
        for i, orb in enumerate(ORBS):
            n_steps = (noon_jd(stop) - noon_jd(first)) * (1440 // step)
            result.append(dict(minutes=step, orb=orb, expected_runs=float(expect[i]),
                               actual_runs=observed[step, orb],
                               expected_triple_times=n_steps * len(ELIGIBLE) * orb ** 2 / 21600))
    return dict(first=first, stop_exclusive=stop, eligible=len(ELIGIBLE),
                max_inner_pair_angles=limits.tolist(), rows=result)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', help='Five-minute arrays from sample_sky.py')
    p.add_argument('--engine', choices=['moshier', 'de440s'], default='de440s')
    a = p.parse_args()
    print(json.dumps([analyze(a.directory, a.engine, y, y + 100) for y in (1900, 2000)], indent=2))
