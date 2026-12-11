"""Exact common-origin sweep for observed grand trines in two centuries of charts."""

import argparse
import json

import numpy as np

from census import TRIPLES, errors_by_pairs, mixed_labels
from sky import NAMES, moshier, noon_jd


def selected_intervals(lon, orb):
    blocks = []
    labels = []
    for ids in TRIPLES:
        points = lon[:, ids]
        m = errors_by_pairs(points)
        hit = m <= orb
        labels.extend(['-'.join(NAMES[b] for b in ids)] * int(hit.sum()))
        sorted_lons = np.sort(points[hit], axis=1)
        residual = sorted_lons - np.array([0., 120., 240.])
        left = np.min(residual, axis=1)
        right = np.max(residual, axis=1)
        if not np.allclose(right - left, m[hit], atol=1e-10, rtol=0):
            raise AssertionError('Residual span differs from worst side error.')
        blocks.append(np.column_stack([left % 30, right % 30, m[hit], mixed_labels(points[hit])]))
    return np.concatenate(blocks), np.array(labels)


def profile(blocks):
    """Partition [0,30) into constant-count intervals (endpoints have zero mass)."""
    edges = np.unique(np.concatenate(([0., 30.], *[b[:, :2].ravel() for b in blocks])))
    values = []
    for b in blocks:
        left, right = b[:, :2].T
        changes = np.zeros(len(edges), dtype=int)
        np.add.at(changes, np.searchsorted(edges, left), 1)
        np.add.at(changes, np.searchsorted(edges, right), -1)
        counts = np.count_nonzero(left > right) + np.cumsum(changes)[:-1]
        widths = np.diff(edges)
        if not np.isclose(widths @ counts, b[:, 2].sum(), rtol=1e-10, atol=1e-10):
            raise AssertionError('Integrated profile differs from sum of exposures.')
        values.append(counts)
    return edges, np.array(values)


def quantile(values, widths, q):
    order = np.argsort(values)
    mass = np.cumsum(widths[order])
    return float(values[order[min(np.searchsorted(mass, q * 30), len(order) - 1)]])


def describe(values, widths, observed, denominator):
    values = np.asarray(values, dtype=np.int64)
    return dict(observed=observed / denominator,
                mean=float(widths @ values / (30 * denominator)),
                minimum=int(values.min()) / denominator,
                q05=quantile(values, widths, .05) / denominator,
                median=quantile(values, widths, .50) / denominator,
                q95=quantile(values, widths, .95) / denominator,
                maximum=int(values.max()) / denominator,
                origin_fraction_at_or_below=float(widths[values <= observed].sum() / 30),
                origin_fraction_at_or_above=float(widths[values >= observed].sum() / 30))


def analyze(lons, orb):
    blocks, labels = zip(*(selected_intervals(lon, orb) for lon in lons))
    edges, counts = profile(blocks)
    widths = np.diff(edges)
    observed = [int(b[:, 3].sum()) for b in blocks]
    totals = [len(b) for b in blocks]
    # Integer cross multiplication keeps ties exact when comparing century differences.
    contrast = counts[1] * totals[0] - counts[0] * totals[1]
    obs_contrast = observed[1] * totals[0] - observed[0] * totals[1]
    descriptions = [describe(vals, widths, obs, n) for vals, obs, n in zip(counts, observed, totals)]
    drivers = []
    for b, names in zip(blocks, labels):
        row = []
        for name in sorted(set(names)):
            subset = b[names == name]
            row.append(dict(bodies=name, triples=len(subset), mixed=int(subset[:, 3].sum()),
                            expected=float(subset[:, 2].sum() / 30)))
        drivers.append(row)
    return dict(orb=orb, epochs=[len(v) for v in lons], triples=totals,
                centuries=descriptions,
                second_minus_first=describe(contrast, widths, obs_contrast, totals[0] * totals[1]),
                bodies=drivers)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--orb', type=float, default=6.)
    args = p.parse_args()
    if not 0 < args.orb < 30:
        p.error('Choose an orb strictly between 0 and 30 degrees.')
    lons = [moshier(np.arange(noon_jd(y), noon_jd(y + 100), dtype=float)) for y in (1900, 2000)]
    result = analyze(lons, args.orb)
    print(json.dumps(result, indent=2))
