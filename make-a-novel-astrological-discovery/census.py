"""Daily-noon census of grand trines in the seven traditional bodies, two centuries."""

import argparse
import itertools
import json
from collections import Counter

import numpy as np

from sky import JplSky, NAMES, moshier, noon_jd

ORBS = (1, 3, 6, 8)
TRIPLES = tuple(itertools.combinations(range(len(NAMES)), 3))


def errors_by_pairs(triple):
    a, b, c = triple.T
    errors = [np.abs(np.abs((v - u + 180) % 360 - 180) - 120)
              for u, v in ((a, b), (b, c), (c, a))]
    return np.maximum.reduce(errors)


def errors_by_gaps(triple):
    ordered = np.sort(triple, axis=1)
    gaps = np.diff(ordered, axis=1, append=ordered[:, :1] + 360)
    # For qualifying grand trines all cyclic gaps are shorter than 180 degrees.
    return np.max(np.abs(gaps - 120), axis=1)


def mixed_labels(triple):
    elements = np.floor(triple / 30).astype(int) % 4
    return np.any(elements != elements[:, :1], axis=1)


def census(lon, other=None):
    result = {w: Counter() for w in ORBS}
    chart_counts = {w: np.zeros(len(lon), dtype=int) for w in ORBS}
    mixed_charts = {w: np.zeros(len(lon), dtype=bool) for w in ORBS}
    for ids in TRIPLES:
        triple = lon[:, ids]
        errors = errors_by_pairs(triple)
        gaps = errors_by_gaps(triple)
        mixed = mixed_labels(triple)
        if other is not None:
            alt = other[:, ids]
            alt_errors, alt_mixed = errors_by_gaps(alt), mixed_labels(alt)
        for w in ORBS:
            hit = errors <= w
            if not np.array_equal(hit, gaps <= w):
                raise AssertionError(f'Angle and gap detectors disagree for {ids} at {w}.')
            chart_counts[w] += hit
            mixed_charts[w] |= hit & mixed
            row = result[w]
            row['triples'] += int(hit.sum())
            row['mixed'] += int((hit & mixed).sum())
            row['exposure_sum'] += float(errors[hit].sum()) / 30
            if other is not None:
                alt_hit = alt_errors <= w
                row['jpl_triples'] += int(alt_hit.sum())
                row['jpl_mixed'] += int((alt_hit & alt_mixed).sum())
                row['membership_disagreements'] += int((hit ^ alt_hit).sum())
                row['mixed_membership_disagreements'] += int(((hit & mixed) ^ (alt_hit & alt_mixed)).sum())
    rows = []
    for w, counts in chart_counts.items():
        row = dict(result[w])
        n = row['triples']
        row.update(orb=w, charts=len(lon), charts_with_trine=int((counts > 0).sum()),
                   charts_with_mixed=int(mixed_charts[w].sum()),
                   mixed_fraction=row['mixed'] / n if n else None,
                   rotation_mean_fraction=row.pop('exposure_sum') / n if n else None,
                   iid_baseline=w / 45)
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jpl', metavar='DE440S_BSP', help='Also compare each classification to JPL DE440s.')
    args = parser.parse_args()
    if noon_jd(2000) != 2451545:
        raise AssertionError('Gregorian J2000 noon epoch mismatch.')
    jpl = JplSky(args.jpl) if args.jpl else None
    output = []
    for first in (1900, 2000):
        days = np.arange(noon_jd(first), noon_jd(first + 100), dtype=float)
        lon = moshier(days)
        alternate = jpl.positions(days) if jpl else None
        century = dict(first_year=first, last_year=first + 99, rows=census(lon, alternate))
        if jpl:
            errs = np.abs((lon - alternate + 180) % 360 - 180) * 3600
            century['max_difference_arcsec_by_body'] = dict(zip(NAMES, errs.max(axis=0).tolist()))
        output.append(century)
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
