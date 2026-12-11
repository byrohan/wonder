"""Verify the grand-trine sign-boundary law by exhaustive integer-grid counts."""

import argparse
import itertools
import json
from fractions import Fraction


def distance(a, b):
    return abs((b - a + 180) % 360 - 180)


def worst_error(points):
    return max(abs(distance(a, b) - 120) for a, b in itertools.combinations(points, 2))


def mixed_elements(points):
    return len({int(x % 360 // 30) % 4 for x in points}) > 1


def verify(orb):
    if not 0 < orb < 30:
        raise ValueError("Use an integer orb between 1 and 29 degrees.")
    shapes = 0
    mixed_origins = 0
    for b, c in itertools.product(range(360), repeat=2):
        points = (0, b, c)
        error = worst_error(points)
        if error > orb:
            continue
        # Half-degree offsets avoid testing only points exactly on sign boundaries.
        # All boundaries of these integer shapes occur at integer origins.
        mixed = sum(mixed_elements([x - i - 0.5 for x in points]) for i in range(30))
        if mixed != error:
            raise AssertionError((points, error, mixed))
        shapes += 1
        mixed_origins += mixed
    predicted_shapes = 2 * (1 + 3 * orb * (orb + 1))
    predicted_mixed = 12 * sum(k * k for k in range(1, orb + 1))
    if (shapes, mixed_origins) != (predicted_shapes, predicted_mixed):
        raise AssertionError((shapes, mixed_origins, predicted_shapes, predicted_mixed))
    return dict(orb=orb, accepted_grid_shapes=shapes, checked_shape_origins=30 * shapes,
                mixed_shape_origins=mixed_origins,
                grid_mixed_fraction=str(Fraction(mixed_origins, 30 * shapes)),
                continuous_uniform_mixed_fraction=str(Fraction(orb, 45)),
                continuous_probability_per_labeled_triple=str(Fraction(orb * orb, 21600)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orbs", type=int, nargs="*", default=[1, 3, 6, 8])
    args = parser.parse_args()
    print(json.dumps([verify(orb) for orb in args.orbs], indent=2))
