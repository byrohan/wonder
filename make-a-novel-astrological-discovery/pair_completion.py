"""Exact checks of the probability of completing a fixed trine with a third body."""

from fractions import Fraction as F
import json

from geometry import mixed_elements, worst_error


def integrate_origins(points):
    cuts = sorted({F(0), F(30), *(x % 30 for x in points)})
    length = F(0)
    for left, right in zip(cuts, cuts[1:]):
        midpoint = (left + right) / 2
        if mixed_elements([x - midpoint for x in points]):
            length += right - left
    return length


def verify(w, d):
    # Direct third-longitude and sign-boundary integration. All changes of slope or
    # acceptance occur on the half-degree mesh for these test cases, so midpoint
    # quadrature integrates the piecewise-linear rotation exposure exactly.
    step = F(1, 2)
    accepted, mixed = F(0), F(0)
    for i in range(720):
        points = [F(0), 120 + d, (i + F(1, 2)) * step]
        if worst_error(points) <= w:
            accepted += step
            mixed += step * integrate_origins(points) / 30
    predicted = (2 * w - abs(d)) if abs(d) <= w else 0
    mixed_length = F(w ** 2, 30) if abs(d) <= w else 0
    if accepted != predicted or mixed != mixed_length:
        raise AssertionError((w, d, accepted, predicted, mixed, mixed_length))
    return accepted / 360, mixed / 360


if __name__ == '__main__':
    count = 0
    for w in (1, 3, 6, 8):
        for n in range(-2 * w - 1, 2 * w + 2):
            verify(w, F(n, 2))
            count += 1
    examples = []
    for d in (0, 3, 6):
        complete, mixed = verify(6, d)
        examples.append(dict(error=d, completion=str(complete), mixed_completion=str(mixed),
                             mixed_given_completion=str(mixed / complete)))
    print(json.dumps(dict(exact_cases=count, six_degree_examples=examples), indent=2))
