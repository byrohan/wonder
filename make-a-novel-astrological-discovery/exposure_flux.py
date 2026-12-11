"""Exact grand-trine time and entry probabilities under independent phase offsets."""

from fractions import Fraction
import json
from random import Random


def hexagon_area(orbs):
    """Area in the two relative offset coordinates for one directed orientation."""
    a, b, c = sorted(orbs)
    if a <= 0:
        return 0 * a
    return 4 * a * b - max(a + b - c, 0) ** 2


def mean_error(orbs):
    """Integrate the maximum error distribution. Simpson is exact on each piece."""
    a, b, c = sorted(map(Fraction, orbs))
    if a <= 0 or c >= 30:
        raise ValueError('Choose three positive tolerances below 30 degrees.')
    end = min(c, a + b)
    knots = sorted(set((Fraction(0), a, b, end)))
    def area(m):
        return hexagon_area([min(m, v) for v in (a, b, c)])
    integral = sum((y - x) * (area(x) + 4 * area((x + y) / 2) + area(y)) / 6
                   for x, y in zip(knots, knots[1:]))
    return end - integral / area(end)


def overlap_area(orb, displacements):
    """One orientation's area shared by accepted configurations at two nearby times."""
    # Sum(directed pair shifts)=0. Center each offset interval between its two positions.
    a, b, c = displacements
    return hexagon_area([orb - abs(x - y) / 2 for x, y in ((a, b), (b, c), (a, c))])


def constant_rates(orb, speeds, step):
    if not 0 < orb < 30 or step <= 0:
        raise ValueError('Use 0 < orb < 30 and a positive sampling interval.')
    spread = max(speeds) - min(speeds)
    if spread * step >= 120 - 2 * orb:
        raise ValueError('Relative motion can connect different orientation patches in one step.')
    area = 3 * orb ** 2
    entry_flux = 2 * orb * spread
    overlap = overlap_area(orb, [x * step for x in speeds])
    detected_flux = (area - overlap) / step
    return dict(occupancy=2 * area / 360 ** 2, entries_per_day=2 * entry_flux / 360 ** 2,
                mean_episode_days=area / entry_flux if entry_flux else None,
                fraction_detected=detected_flux / entry_flux if entry_flux else None)


def verify():
    # Independently integrate polygon areas on a midpoint lattice and evaluate
    # endpoint memberships independently of the formulas.
    checks = []
    for limits in [(3, 6, 9), (4, 6, 7), (6, 6, 6)]:
        a, b, c = limits
        count, error_sum = 0, 0.
        n = 250
        for i in range(n):
            x = -a + (i + 0.5) * 2 * a / n
            for j in range(n):
                y = -b + (j + 0.5) * 2 * b / n
                if abs(x - y) <= c:
                    count += 1
                    error_sum += max(abs(x), abs(y), abs(x - y))
        expected = float(mean_error(limits))
        if abs(error_sum / count - expected) > .02:
            raise AssertionError((limits, error_sum / count, expected))
        checks.append(dict(orbs=limits, area=hexagon_area(limits), mean_worst_error=expected,
                           midpoint_mean=error_sum / count, mixed_fraction=expected / 30))
    rng = Random(9427)
    w, shifts = 6, [1., 2., -3.]
    n, both = 250000, 0
    for _ in range(n):
        x, y = rng.uniform(-w, w), rng.uniform(-w, w)
        if abs(x - y) <= w:
            nx, ny = x + shifts[1] - shifts[0], y + shifts[2] - shifts[0]
            both += max(abs(nx), abs(ny), abs(nx - ny)) <= w
    measured = both / n * (2 * w) ** 2
    expected = overlap_area(w, shifts)
    if abs(measured - expected) > 0.6:
        raise AssertionError((measured, expected))
    return dict(unequal_orbs=checks, overlap_area=expected, monte_carlo_overlap_area=measured,
                constant_speed_example=constant_rates(w, shifts, 1))


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
