#!/usr/bin/env python3
"""Second, independently written checker (by common difference rather than by endpoints).
python3 check2.py best.txt"""
import sys
xs = sorted(int(t) for t in open(sys.argv[1] if len(sys.argv) > 1 else "best.txt").read().split())
assert xs == sorted(set(xs)) and xs[0] >= 1 and xs[-1] <= 200, "not a set inside 1..200"
m = 0
for x in xs: m |= 1 << x
hits = [(d, bin(m & (m >> d) & (m >> 2 * d)).count("1")) for d in range(1, 100)]
bad = [(d, k) for d, k in hits if k]
print("size", len(xs), "| progressions found:", sum(k for _, k in bad))
sys.exit(1 if bad else 0)
