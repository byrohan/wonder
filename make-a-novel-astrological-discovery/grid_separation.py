"""Exact two-grid overlap checks and model dates for the Lahiri exclusion at 6 degrees."""

from datetime import datetime, timedelta
import itertools
import json

import numpy as np

from dual_zodiac import lahiri
from geometry import mixed_elements, worst_error
from sky import noon_jd


def exact_checks():
    checks = 0
    for x, y in itertools.product(range(-6, 7), repeat=2):
        points = (0, 120 + x, 240 + y)
        size = worst_error(points)
        if size > 6:
            continue

        def mix(origin):
            return mixed_elements([v - origin for v in points])

        for d in np.arange(0, 15.5, 0.5):
            # With these data all transition points are integer or half-integer.
            observed = sum(mix(i / 2 + 0.25) and mix(i / 2 + 0.25 + d) for i in range(60))
            if observed != 2 * max(0, size - d):
                raise AssertionError((points, d, size, observed))
            checks += 1
    return checks


def signed_margin(jd):
    a = lahiri(np.atleast_1d(jd))
    return np.abs((a + 15) % 30 - 15) - 6


def stamp(jd):
    return (datetime(2000, 1, 1, 12) + timedelta(days=float(jd) - 2451545)).isoformat(
        timespec="seconds"
    )


def transitions():
    # True Lahiri includes nutation. Search around every near-threshold day,
    # including days whose two endpoints have the same classification.
    days = np.arange(noon_jd(100) - 0.5, noon_jd(2100) + 0.5)
    values = signed_margin(days)
    possible = np.minimum(np.abs(values[1:]), np.abs(values[:-1])) <= 0.02
    possible |= (values[1:] >= 0) != (values[:-1] >= 0)
    hours = np.unique((days[:-1][possible, None] + np.arange(25) / 24).ravel())
    vals = signed_margin(hours)
    edges = np.flatnonzero(((vals[1:] >= 0) != (vals[:-1] >= 0)) & (np.diff(hours) < 0.05))
    roots = []
    for i in edges:
        left, right = hours[i : i + 2]
        positive = vals[i] >= 0
        for _ in range(25):
            middle = (left + right) / 2
            if (signed_margin(middle)[0] >= 0) == positive:
                left = middle
            else:
                right = middle
        roots.append(
            dict(
                jd_tt=(left + right) / 2,
                approximate_tt=stamp((left + right) / 2),
                exclusion_begins=bool(not positive),
            )
        )
    return roots


if __name__ == "__main__":
    print(
        json.dumps(
            dict(exact_shape_offset_cases=exact_checks(), detected_cutoffs=transitions()), indent=2
        )
    )
