"""Test the overlap law on the predeclared 2100–2699 five-minute extension."""

import argparse
import json
import numpy as np

from dual_zodiac import classifications, iid_joint, joint_fraction

BINS = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 15.000001]


def summarize(directory, engine, first, stop):
    tallies = np.zeros((len(BINS) - 1, 7))
    for y in range(first, stop):
        rows, error, d, tropical, sidereal = classifications(directory, y, engine, 6)
        group = np.searchsorted(BINS, d, side="right") - 1
        measures = [
            np.ones(len(rows)),
            tropical,
            sidereal,
            tropical & sidereal,
            error / 30,
            joint_fraction(error, d),
            iid_joint(6, d),
        ]
        for j, w in enumerate(measures):
            tallies[:, j] += np.bincount(group, weights=w, minlength=len(tallies))
    bins = []
    for i, (n, t, s, j, et, ej, iid) in enumerate(tallies):
        bins.append(
            dict(
                minimum_spacing=BINS[i],
                maximum_spacing=min(15.0, BINS[i + 1]),
                qualifying=int(n),
                tropical_mixed=int(t),
                lahiri_mixed=int(s),
                both_mixed=int(j),
                also_lahiri_given_tropical=float(j / t) if t else None,
                fraction_expected_under_shared_rotation=float(ej / et) if et else None,
                fraction_under_iid_shapes=float(iid / (n * 6 / 45)) if n else None,
                mixed_set_jaccard=float(j / (t + s - j)) if t + s - j else None,
            )
        )
    return dict(first=first, stop_exclusive=stop, engine=engine, orb=6, bins=bins)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog")
    p.add_argument("--engine", choices=["de441p2", "moshier"], default="de441p2")
    p.add_argument("--first", type=int, default=2100)
    p.add_argument("--stop", type=int, default=2700)
    a = p.parse_args()
    print(json.dumps(summarize(a.catalog, a.engine, a.first, a.stop), indent=2))
