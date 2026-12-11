"""Compare overlapping historical windows with their own shape-conditioned expectations."""

import argparse
import json

import numpy as np

from catalog import record_path
from census import errors_by_pairs, mixed_labels

LENGTHS = [10, 25, 50, 100, 200, 500]


def annual(directory, first, stop, engine):
    tally = []
    for year in range(first, stop):
        rows = np.load(record_path(directory, engine, year), allow_pickle=False)
        error = errors_by_pairs(rows["lon"])
        inside = error <= 6
        count = int(inside.sum())
        mixed = int(mixed_labels(rows["lon"][inside]).sum())
        tally.append([count, mixed, float(error[inside].sum() / 30)])
    return np.asarray(tally)


def experiment(directory, first=100, stop=1900):
    years = annual(directory, first, stop, "de441")
    cumulative = np.vstack([np.zeros(3), years.cumsum(axis=0)])
    modern = annual(directory, 2000, 2100, "de440s").sum(axis=0)
    comparison = modern[1] / modern[0]
    rows = []
    for n in LENGTHS:
        if n > len(years):
            continue
        windows = cumulative[n:] - cumulative[:-n]
        valid = windows[:, 0] > 0
        fractions = windows[valid, 1] / windows[valid, 0]
        expected = windows[valid, 2] / windows[valid, 0]
        gaps = fractions - expected
        starts = first + np.flatnonzero(valid)
        lo, hi = int(np.argmin(fractions)), int(np.argmax(fractions))
        row = dict(
            years=n,
            windows=len(windows),
            defined=int(valid.sum()),
            minimum_fraction=float(fractions[lo]),
            minimum_start=int(starts[lo]),
            maximum_fraction=float(fractions[hi]),
            maximum_start=int(starts[hi]),
            q05_median_q95_fraction=np.quantile(fractions, [0.05, 0.5, 0.95]).tolist(),
            q05_median_q95_gap=np.quantile(gaps, [0.05, 0.5, 0.95]).tolist(),
            within_2_percentage_points=int((np.abs(gaps) <= 0.02).sum()),
            fraction_within_2_points=float(np.mean(np.abs(gaps) <= 0.02)),
        )
        if n == 100:
            row["at_or_below_2000_2099"] = int((fractions <= comparison).sum())
            row["modern_fraction"] = float(comparison)
        rows.append(row)
    return dict(first=first, stop_exclusive=stop, orb=6, windows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog")
    p.add_argument("--first", type=int, default=100)
    p.add_argument("--stop", type=int, default=1900)
    a = p.parse_args()
    if a.stop - a.first < min(LENGTHS) or not 100 <= a.first < a.stop <= 1900:
        p.error("Use at least ten complete years in [100,1900).")
    print(json.dumps(experiment(a.catalog, a.first, a.stop), indent=2))
