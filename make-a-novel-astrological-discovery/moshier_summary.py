"""Summarize the complete seven-body Moshier five-minute census from 100 to 2099 CE."""

import argparse
import json

from windows import annual


def summarize(directory):
    centuries = annual(directory, 100, 2100, 'moshier').reshape(20, 100, 3).sum(axis=1)
    n, mixed, _ = centuries.sum(axis=0)
    rows = []
    for first, (count, m, expected) in zip(range(100, 2100, 100), centuries):
        rows.append(dict(first=first, qualifying=int(count), mixed=int(m),
                         mixed_fraction=float(m / count), mean_rotated_mixed_fraction=float(expected / count)))
    return dict(model='Moshier', first=100, stop_exclusive=2100, orb=6,
                qualifying=int(n), mixed=int(mixed), mixed_fraction=float(mixed / n), centuries=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog')
    args = parser.parse_args()
    print(json.dumps(summarize(args.catalog), indent=2))
