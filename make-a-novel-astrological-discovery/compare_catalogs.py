"""Compare the identities of grand trines in two sparse catalogs, including mixed labels."""

import argparse
import json
import numpy as np

from catalog import record_path
from census import ORBS, TRIPLES, errors_by_pairs, mixed_labels


def selections(directory, engine, year):
    records = np.load(record_path(directory, engine, year), allow_pickle=False)
    keys = records['tick'] * len(TRIPLES) + records['triple']
    i = np.argsort(keys)
    return keys[i], errors_by_pairs(records['lon'])[i], mixed_labels(records['lon'])[i]


def tally(directory, engines, first, stop):
    output = []
    for begin in range(first, stop, 100):
        end = min(begin + 100, stop)
        by_orb = {w: dict(orb=w, first_only=0, second_only=0, first_only_mixed=0, second_only_mixed=0)
                  for w in ORBS}
        for year in range(begin, end):
            (ak, ae, am), (bk, be, bm) = [selections(directory, e, year) for e in engines]
            for w, row in by_orb.items():
                aa, bb = ae <= w, be <= w
                for suffix, a, b in [('', ak[aa], bk[bb]), ('_mixed', ak[aa & am], bk[bb & bm])]:
                    overlap = len(np.intersect1d(a, b, assume_unique=True))
                    row['first_only' + suffix] += len(a) - overlap
                    row['second_only' + suffix] += len(b) - overlap
        output.append(dict(first=begin, stop_exclusive=end, engines=list(engines), counts=list(by_orb.values())))
    return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory')
    p.add_argument('first', type=int)
    p.add_argument('stop', type=int)
    p.add_argument('engines', nargs=2, choices=['de440s', 'de441', 'moshier'])
    a = p.parse_args()
    print(json.dumps(tally(a.directory, a.engines, a.first, a.stop), indent=2))
