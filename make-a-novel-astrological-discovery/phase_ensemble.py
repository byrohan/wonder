"""Independent constant rotations of five body groups over two complete centuries."""

import argparse
import itertools
import json
import sys

import numpy as np

from origins import analyze as shared_origin_sweep
from phase_null import ELIGIBLE, entry_areas
from sample_sky import cache_path
from sky import noon_jd

W = 6
PAIRS = sorted({p for t in ELIGIBLE for p in itertools.combinations(t, 2)})
GROUP = [0, 1, 0, 0, 2, 3, 4]
SEED = 795571


def load_six_hour(directory):
    blocks = [np.load(cache_path(directory, 'de440s', 5, y), mmap_mode='r',
                      allow_pickle=False)[::72].copy() for y in range(1900, 2100)]
    return np.ascontiguousarray(np.concatenate(blocks).T)


def one_draw(base, split, offsets):
    lon = base + offsets[GROUP, None]
    lon -= (lon >= 360) * 360
    element = (lon / 30).astype(np.uint8) % 4
    good = {}
    for a, b in PAIRS:
        dist = np.abs(lon[a] - lon[b])
        good[a, b] = (((dist >= 120 - W) & (dist <= 120 + W)) |
                      ((dist >= 240 - W) & (dist <= 240 + W)))
    sums = np.zeros((2, 3), dtype=np.int64)
    for a, b, c in ELIGIBLE:
        hit = np.flatnonzero(good[a, b] & good[a, c] & good[b, c])
        cut = hit.searchsorted(split)
        for century, ticks in enumerate((hit[:cut], hit[cut:])):
            if not len(ticks):
                continue
            mixed = (element[a, ticks] != element[b, ticks]) | (element[a, ticks] != element[c, ticks])
            sums[century] += len(ticks), mixed.sum(), 1 + np.count_nonzero(np.diff(ticks) != 1)
    return sums


def expectation(lon):
    moves = (np.diff(lon.T, axis=0) + 180) % 360 - 180
    entry = sum(entry_areas(moves[:, t], [W])[0] for t in ELIGIBLE)
    runs = (len(ELIGIBLE) * 3 * W ** 2 + entry) * 2 / 360 ** 2
    hits = lon.shape[1] * len(ELIGIBLE) * W ** 2 / 21600
    return [hits, hits * W / 45, runs]


def experiment(directory, repeats):
    if repeats < 2:
        raise ValueError('Use at least two independent draws.')
    base = load_six_hour(directory)
    split = 4 * (noon_jd(2000) - noon_jd(1900))
    observed = one_draw(base, split, np.zeros(5))
    shared_origin = shared_origin_sweep([base[:, :split].T, base[:, split:].T], W)['second_minus_first']
    theory = np.array([expectation(base[:, :split]), expectation(base[:, split:])])
    draws = np.empty((repeats, 2, 3), dtype=np.int64)
    rng = np.random.Generator(np.random.PCG64(SEED))
    for i, offsets in enumerate(rng.uniform(0, 360, size=(repeats, 5))):
        draws[i] = one_draw(base, split, offsets)
        if (i + 1) % 1024 == 0:
            print(f'{i + 1}/{repeats} rotations finished', file=sys.stderr, flush=True)
    if np.any(draws[:, :, 0] == 0):
        raise ValueError('A rotation has an undefined mixed fraction.')
    differences = np.diff(draws[:, :, 1] / draws[:, :, 0], axis=1)[:, 0]
    actual = observed[1, 1] / observed[1, 0] - observed[0, 1] / observed[0, 0]
    # Compare rational differences without threshold rounding or integer overflow.
    numerator = draws[:, 1, 1] * draws[:, 0, 0] - draws[:, 0, 1] * draws[:, 1, 0]
    denominator = draws[:, 0, 0] * draws[:, 1, 0]
    obs_num = int(observed[1, 1] * observed[0, 0] - observed[0, 1] * observed[1, 0])
    obs_den = int(observed[0, 0] * observed[1, 0])
    below = sum(int(n) * obs_den <= obs_num * int(d) for n, d in zip(numerator, denominator))
    z = below / repeats
    mean = draws.mean(axis=0)
    se = draws.std(axis=0, ddof=1) / np.sqrt(repeats)
    return dict(repeats=repeats, seed=SEED, orb=W, step_hours=6,
                columns=['qualifying_triple_times', 'mixed_triple_times', 'sampled_runs'],
                observed=observed.tolist(), theoretical_mean=theory.tolist(),
                simulated_mean=mean.tolist(), simulated_mean_standard_error=se.tolist(),
                mean_minus_theory_in_standard_errors=((mean - theory) / se).tolist(),
                observed_second_minus_first=actual, common_origin_contrast=shared_origin,
                simulated_difference_quantiles_05_50_95=np.quantile(differences, [.05, .5, .95]).tolist(),
                as_negative_or_more=below, fraction_as_negative_or_more=z,
                monte_carlo_standard_error=float(np.sqrt(z * (1 - z) / repeats)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', help='Five-minute DE440s longitude cache from sample_sky.py')
    p.add_argument('--repeats', type=int, default=16384)
    a = p.parse_args()
    print(json.dumps(experiment(a.directory, a.repeats), indent=2))
