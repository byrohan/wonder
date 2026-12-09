#!/usr/bin/env python3
"""Randomized local search for a large 3-AP-free subset of {1..N}.
usage: python3 search.py [seconds=60] [seed=1] [N=200] [out=best.txt]
cnt[x] = number of pairs in S that would make a progression with x; x can be
added iff cnt[x]==0. When stuck, kick out 1-3 random members and refill."""
import sys, random, time
secs = float(sys.argv[1]) if len(sys.argv) > 1 else 60
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
N = int(sys.argv[3]) if len(sys.argv) > 3 else 200
out = sys.argv[4] if len(sys.argv) > 4 else "best.txt"
rnd = random.Random(seed)
S = set(); cnt = [0] * (N + 1)
def upd(x, d):
    for s in S:
        if s == x: continue
        for y in (2 * s - x, 2 * x - s):
            if 1 <= y <= N: cnt[y] += d
        if (s + x) % 2 == 0: cnt[(s + x) // 2] += d
def add(x): upd(x, 1); S.add(x)
def rem(x): S.discard(x); upd(x, -1)
def fill():
    while True:
        free = [x for x in range(1, N + 1) if cnt[x] == 0 and x not in S]
        if not free: return
        add(rnd.choice(free))
fill(); best = set(S); t0 = time.time(); it = 0
while time.time() - t0 < secs:
    it += 1
    old = set(S)
    for x in rnd.sample(sorted(S), rnd.choice((1, 1, 2, 2, 3))): rem(x)
    fill()
    if len(S) > len(best):
        best = set(S); print("size", len(best), "at %.1fs" % (time.time() - t0), flush=True)
    elif len(S) < len(old) and rnd.random() > 0.02:   # mostly reject worsening moves
        for x in S - old: rem(x)
        for x in old - S: add(x)
open(out, "w").write(" ".join(map(str, sorted(best))) + "\n")
print("final size", len(best), "iterations", it, "->", out)
