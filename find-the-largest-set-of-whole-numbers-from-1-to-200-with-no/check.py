#!/usr/bin/env python3
"""Checker: python3 check.py best.txt  -> prints size and OK / FAIL."""
import sys
nums = [int(t) for t in open(sys.argv[1] if len(sys.argv) > 1 else "best.txt").read().split()]
s = set(nums)
ok = len(s) == len(nums) and all(1 <= x <= 200 for x in nums)
bad = [(a, (a + c) // 2, c) for a in s for c in s if a < c and (a + c) % 2 == 0 and (a + c) // 2 in s]
print("size", len(s))
print("OK: no three-term arithmetic progression, all in 1..200" if ok and not bad else "FAIL %s" % bad[:5])
sys.exit(0 if ok and not bad else 1)
