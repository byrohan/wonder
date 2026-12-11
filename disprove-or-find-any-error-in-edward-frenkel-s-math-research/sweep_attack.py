#!/usr/bin/env python3
"""Random sweep of higher_spin_attack.run: seeded random chains (1-3 sites, spins 1/2..3/2,
parameters drawn from a small set that forces resonances c_i/c_j in q^Z as well as generic ratios),
random twist v.  Any line marked FAILURE would be a candidate counterexample to
Theorems 5.3/5.9/5.11/5.17 or the Bethe equations (5.24)."""
import random
import sys
from fractions import Fraction
from higher_spin_attack import run

random.seed(20261211)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
bad = 0
for t in range(N):
    qv = random.choice(["2", "3", "3/2", "5/2", "1/2", "-2"])
    n = random.choice([1, 2, 2, 3])
    sites = []
    for _ in range(n):
        R = random.choice([1, 1, 2, 3] if n < 3 else [1, 1, 2])
        if random.random() < 0.6:
            c = Fraction(qv) ** random.randint(-4, 4)
        else:
            c = Fraction(random.randint(1, 9), random.randint(1, 9))
        sites.append((R, str(c)))
    vv = str(Fraction(random.randint(1, 9), random.randint(10, 19)))
    if not run(qv, sites, vv):
        bad += 1
print("random chains tested: %d ; failures: %d" % (N, bad))
sys.exit(1 if bad else 0)
