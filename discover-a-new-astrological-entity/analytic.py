"""Mean-motion (analytic) check of every planet-pair figure, independent of the
JPL ephemeris files: uses only published mean sidereal periods.

Mean longitude rates (deg/Julian century, J2000 frame, Standish 1992 /
Simon et al. 1994 'Keplerian elements for approximate positions', JPL SSD).
For a pair with mean motions na > nb the synodic period is S = 360/(na-nb)
and each conjunction advances by S*nb degrees. After n conjunctions the
figure has rotated by wrap(n*S*nb), so the drift is that / (n*S), plus
general precession (1.397 deg/century) for the tropical zodiac.
Perihelion motion is ignored. That is exact for circular orbits; for real
orbits it is what the numerical run averages to.
"""
import math
from itertools import combinations

RATES = {  # mean longitude rate, deg per Julian century (JPL approx. elements, 1800-2050 table)
    "Mercury": 149472.67411175, "Venus": 58517.81538729, "Earth": 35999.37244981,
    "Mars": 19140.30268499, "Jupiter": 3034.74612775, "Saturn": 1222.49362201,
    "Uranus": 428.48202785, "Neptune": 218.45945325, "Pluto": 145.20780515}
PREC = 1.397


def wrap(x):
    return (x + 180) % 360 - 180


rows = []
for a, b in combinations(RATES, 2):
    na, nb = RATES[a], RATES[b]
    S = 360 / (na - nb)  # centuries
    step = S * nb
    for n in range(1, 61):
        k = round(n * step / 360) % n if n > 1 else 0
        if n > 1 and math.gcd(n, k) != 1:
            continue
        d = wrap(n * step)
        rows.append((a, b, n, k, n * S * 100, d / (n * S) + PREC, d))
best = {}
for r in rows:
    # polygon figures only (n >= 2), rotating < 25% of the vertex spacing per return
    if r[2] < 2 or abs(r[6]) >= 0.25 * 360 / r[2]:
        continue
    key = (r[0], r[1])
    if key not in best or abs(r[5]) < abs(best[key][5]):
        best[key] = r
print(f"{'pair':18s} {'{n/k}':8s} {'period y':>9s} {'drift tropical deg/c':>21s} {'rotation/return':>16s}")
for r in sorted(best.values(), key=lambda r: abs(r[5]))[:15]:
    print(f"{r[0] + '-' + r[1]:18s} {'{%d/%d}' % (r[2], r[3]):8s} {r[4]:9.1f} {r[5]:21.2f} {r[6]:16.2f}")
