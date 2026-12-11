"""Decompose alignment counts into uniform, pair, three-body and orientation terms."""

import argparse
import itertools
import json

import numpy as np

from catalog import STEP, record_path
from census import TRIPLES, errors_by_pairs, mixed_labels
from sample_sky import cache_path
from sky import NAMES


def span(directory, cat_directory, engine, first, stop, w):
    per_triple = w * w / 21600
    per_mixed = per_triple * w / 45
    completed = np.zeros((len(NAMES), len(NAMES), 2))
    exposure = 0.
    actual, mixed, epochs = 0, 0, 0
    for year in range(first, stop):
        lon = np.load(cache_path(directory, engine, STEP, year), mmap_mode='r', allow_pickle=False)
        records = np.load(record_path(cat_directory, engine, year), allow_pickle=False)
        epochs += len(lon)
        for a, b in itertools.combinations(range(len(NAMES)), 2):
            arc = np.abs((lon[:, a] - lon[:, b] + 180) % 360 - 180)
            d = np.abs(arc - 120)
            inside = d[d <= w]
            completed[a, b, 0] += (2 * w * len(inside) - inside.sum()) / 360
            completed[a, b, 1] += len(inside) * w * w / (360 * 30)
        errors = errors_by_pairs(records['lon'])
        hit = errors <= w
        actual += int(hit.sum())
        exposure += float(errors[hit].sum()) / 30
        mixed += int(mixed_labels(records['lon'][hit]).sum())
    # Each pair belongs to five triples. Report per 10,000 chart epochs.
    scale = 10000 / epochs
    base = np.array([per_triple, per_mixed]) * len(TRIPLES) * 10000
    pairs = []
    for a, b in itertools.combinations(range(len(NAMES)), 2):
        effect = (completed[a, b] / epochs - [per_triple, per_mixed]) * (len(NAMES)-2) * 10000
        pairs.append(dict(pair=[NAMES[a], NAMES[b]], trines=float(effect[0]), mixed=float(effect[1])))
    pair_sum = np.array([sum(r[k] for r in pairs) for k in ['trines', 'mixed']])
    third = np.array([actual, exposure]) * scale - base - pair_sum
    orientation = (mixed - exposure) * scale
    return dict(first=first, stop_exclusive=stop, orb=w, epochs=epochs, qualifying=actual, mixed=mixed,
                terms_per_10000=dict(uniform=base.tolist(), pairs=pair_sum.tolist(),
                                     three_body=third.tolist(), orientation=[0., orientation],
                                     observed=[actual * scale, mixed * scale]),
                pair_contributions_per_10000=pairs)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('longitude_cache')
    p.add_argument('catalog')
    p.add_argument('--engine', default='de440s', choices=['moshier', 'de440s'])
    p.add_argument('--orb', type=float, default=6)
    a = p.parse_args()
    if not 0 < a.orb <= 8:
        p.error('The catalog supports 0 < orb <= 8.')
    print(json.dumps([span(a.longitude_cache, a.catalog, a.engine, y, y + 100, a.orb)
                      for y in (1900, 2000)], indent=2))
