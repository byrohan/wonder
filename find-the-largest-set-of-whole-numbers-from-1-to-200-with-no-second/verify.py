#!/usr/bin/env python3
"""Independent checker (written by a different agent, not derived from check.py/check2.py).
Usage: python3 verify.py FILE [FILE...]
For each file: reads whitespace-separated integers, requires them distinct and in 1..200,
then tests every triple i<j<k of the sorted list directly for x[j]-x[i] == x[k]-x[j].
Prints size and PASS/FAIL; exit code 1 if any file fails."""
import sys
from itertools import combinations
bad_any = False
for fn in sys.argv[1:] or ["best.txt"]:
    xs = [int(t) for t in open(fn).read().split()]
    probs = []
    if len(set(xs)) != len(xs): probs.append("duplicates")
    if any(x < 1 or x > 200 for x in xs): probs.append("out of range 1..200")
    xs = sorted(set(xs))
    aps = [(a, b, c) for a, b, c in combinations(xs, 3) if b - a == c - b]
    if aps: probs.append("progressions: %s" % aps[:5])
    print(fn, "size", len(xs), "PASS" if not probs else "FAIL " + "; ".join(probs))
    bad_any |= bool(probs)
sys.exit(1 if bad_any else 0)
