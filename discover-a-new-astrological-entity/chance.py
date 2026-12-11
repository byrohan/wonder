"""Look-elsewhere test: is a figure as slow as the Jupiter-Neptune 13-gon unusual?

Statistic (same rule as analytic.py and the README claim): over all body
pairs, the smallest |drift| (deg/century, fixed frame, no precession) of any
polygon figure with 2 <= n <= 13 vertices whose period is <= 200 years and
whose rotation per return is < 25% of the vertex spacing.

Real solar system (mean motions, 9 bodies): computed below.
Null model: 20,000 synthetic systems. Each keeps the real periods but
multiplies each by an independent random factor exp(U(-s, s)), with s = 0.1
(about +/-10%). That preserves the overall architecture (which pairs are fast
or slow) and scrambles the exact period ratios that make figures close.
The p-value is the fraction of synthetic systems whose statistic is at least
as small as the real one.
"""
import math
import random
import sys
from itertools import combinations

P = {"Mercury": 0.2408467, "Venus": 0.6151973, "Earth": 1.0000174, "Mars": 1.8808476, "Jupiter": 11.862615,
     "Saturn": 29.447498, "Uranus": 84.016846, "Neptune": 164.79132, "Pluto": 247.92065}


def wrap(x):
    return (x + 180) % 360 - 180


def stat(periods, nmax=13, pmax=200.0):
    best, arg = float("inf"), None
    names = list(periods)
    for a, b in combinations(names, 2):
        pa, pb = sorted((periods[a], periods[b]))
        S = 1 / (1 / pa - 1 / pb)  # years
        step = 360 * S / pb
        for n in range(2, nmax + 1):
            if n * S > pmax:
                break
            k = round(n * step / 360) % n
            if math.gcd(n, k) != 1:
                continue
            d = wrap(n * step)
            if abs(d) >= 0.25 * 360 / n:
                continue
            drift = abs(d) / (n * S) * 100
            if drift < best:
                best, arg = drift, (a, b, n, k, n * S)
    return best, arg


real, arg = stat(P)
print(f"real solar system: min drift {real:.3f} deg/century (fixed frame) from {arg}")
random.seed(1)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
for s in (0.05, 0.1, 0.2):
    hits = 0
    for _ in range(N):
        q = {k: v * math.exp(random.uniform(-s, s)) for k, v in P.items()}
        if stat(q)[0] <= real:
            hits += 1
    print(f"null s={s}: {hits}/{N} synthetic systems at least as slow -> p = {hits / N:.3f}")


# Second statistic: closure quality, |rotation per return| / vertex spacing
# (dimensionless; the Venus pentagram is 2.4/72 = 3.3%), same figure rules.
def closure(periods, nmax=13, pmax=200.0):
    best, arg = float("inf"), None
    for a, b in combinations(list(periods), 2):
        pa, pb = sorted((periods[a], periods[b]))
        S = 1 / (1 / pa - 1 / pb)
        step = 360 * S / pb
        for n in range(2, nmax + 1):
            if n * S > pmax:
                break
            k = round(n * step / 360) % n
            if math.gcd(n, k) != 1:
                continue
            f = abs(wrap(n * step)) / (360 / n)
            if f < best:
                best, arg = f, (a, b, n, k, round(n * S, 2))
    return best, arg


realc, argc = closure(P)
print(f"\nreal solar system: best closure {100 * realc:.2f}% of spacing per return from {argc}")
random.seed(2)
for s in (0.05, 0.1, 0.2):
    hits = sum(closure({k: v * math.exp(random.uniform(-s, s)) for k, v in P.items()})[0] <= realc for _ in range(N))
    print(f"null s={s}: {hits}/{N} synthetic systems at least as closed -> p = {hits / N:.3f}")
