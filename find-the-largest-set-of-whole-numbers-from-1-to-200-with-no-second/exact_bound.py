#!/usr/bin/env python3
"""Proved (not cited) upper bound on the largest 3-AP-free subset of 1..200.
Step 1: exact r(n) for small n by exhaustive depth-first search. r(n) is r(n-1) or r(n-1)+1;
        it is r(n-1)+1 only if a progression-free set of that size exists in 1..n containing n.
        The search picks members from n downward and prunes with the already-proved r(p):
        at most r(p) more members fit in 1..p.
Step 2: any 3-AP-free subset of an interval of length a+b splits into pieces of length a and b,
        so r(a+b) <= r(a)+r(b). A small DP gives the best bound for 200 from the exact values.
Usage: python3 exact_bound.py [SECONDS=40] [MAXN=200]
Stops at MAXN or when SECONDS run out, whichever is first (more exact values -> better bound).
"python3 exact_bound.py 600 69" gives the same output on any machine (about 20 s here)."""
import sys, time
sys.setrecursionlimit(10000)
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 40
maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 200
t0 = time.time()
r = [0, 1, 2]
class Timeout(Exception): pass
def exists(n, target):
    """is there a 3-AP-free subset of 1..n of size target that contains n?"""
    chosen = [n]
    def go(p, forb):          # p: largest number still undecided; forb: bitmask of forbidden numbers
        if len(chosen) == target: return True
        if time.time() - t0 > budget: raise Timeout
        while p >= 1:
            if len(chosen) + r[p] < target: return False
            if not (forb >> p) & 1:
                f = forb
                for c in chosen:            # p < c: adding p forbids 2p-c (below p)
                    q = 2 * p - c
                    if q >= 1: f |= 1 << q
                chosen.append(p)
                if go(p - 1, f): return True
                chosen.pop()
            p -= 1
        return False
    return go(n - 1, 0)
try:
    while len(r) <= maxn:
        n = len(r)
        r.append(r[n - 1] + 1 if exists(n, r[n - 1] + 1) else r[n - 1])
except Timeout:
    pass
m = len(r) - 1
print("exact r(n) proved for n = 1..%d:" % m, " ".join(map(str, r[1:])))
INF = 10 ** 9
ub = [0] + [INF] * 200
for n in range(1, 201):
    ub[n] = min(ub[n - k] + r[k] for k in range(1, min(n, m) + 1))
print("proved upper bound: no 3-AP-free subset of 1..200 has more than", ub[200], "numbers")
