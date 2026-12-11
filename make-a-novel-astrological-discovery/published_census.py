"""Reconstruct a published 1940–2009 ten-body, six-hour grand-trine census."""

import itertools
import json

import numpy as np
import swisseph as swe

from census import errors_by_gaps, mixed_labels
from sky import noon_jd

BODIES = [swe.SUN, swe.MOON, swe.MERCURY, swe.VENUS, swe.MARS, swe.JUPITER, swe.SATURN,
          swe.URANUS, swe.NEPTUNE, swe.PLUTO]


def reconstruct():
    counts = {w: 0 for w in (1, 2, 3, 5, 8)}
    rounded = dict.fromkeys(counts, 0)
    qualifying = mixed = epochs = multiple = 0
    decades = []
    for y in range(1940, 2010, 10):
        jd = np.arange(noon_jd(y) - .5, noon_jd(y + 10) - .5, .25)
        lon = np.array([[swe.calc_ut(float(t), b, swe.FLG_MOSEPH)[0][0] for b in BODIES] for t in jd])
        charts = {w: np.zeros(len(jd), dtype=int) for w in counts}
        closest = np.full(len(jd), np.inf)
        for ids in itertools.combinations(range(10), 3):
            p = lon[:, ids]
            m = errors_by_gaps(p)
            np.minimum(closest, m, out=closest)
            for w, c in charts.items():
                c += (m <= w)
            hit = m <= 8
            qualifying += int(hit.sum())
            mixed += int(mixed_labels(p[hit]).sum())
        for w, c in charts.items():
            counts[w] += int(np.count_nonzero(c))
            rounded[w] += int(((closest <= 8) & (np.round(closest, 1) <= w)).sum())
        multiple += int((charts[8] >= 2).sum())
        epochs += len(jd)
        decades.append(dict(start=y, epochs=len(jd), charts_with_trine=int(np.count_nonzero(charts[8]))))
    return dict(epochs=epochs, charts_with_at_least_one=counts,
                percent_of_charts={w: 100 * n / epochs for w, n in counts.items()},
                percent_with_rounded_subthreshold={w: 100 * n / epochs for w, n in rounded.items()},
                eight_degree_triple_times=qualifying, eight_degree_mixed=mixed,
                mixed_percent=100 * mixed / qualifying, multiple_given_any_percent=100 * multiple / counts[8],
                decades=decades)


if __name__ == '__main__':
    print(json.dumps(reconstruct(), indent=2))
