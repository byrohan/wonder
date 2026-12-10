#!/usr/bin/env python3
"""Forced-insertion tabu search for large 3-AP-free subsets of 1..N (different method from
the earlier agent's add/kick search): repeatedly pick a number not in the set, insert it,
and evict every member that now forms a progression with it; evicted numbers are tabu for
a while. Among candidate insertions choose the one evicting fewest (ties random).
Usage: python3 search2.py SEED SECONDS OUTFILE [N]"""
import sys, random, time
seed, secs, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
N = int(sys.argv[4]) if len(sys.argv) > 4 else 200
rnd = random.Random(seed)
ins = [False] * (N + 1)
S = set()
def victims(v):
    """members that would be in a 3-AP with v if v were added (one per AP, random choice)"""
    vs = set()
    for a in S:
        d = v - a
        # v, a as two terms; third term options
        for t in (a - d, v + d):          # a middle / v middle ... third outside
            if 1 <= t <= N and ins[t]: vs.add(rnd.choice((a, t)))
        if d % 2 == 0 and ins[a + d // 2]: vs.add(rnd.choice((a, a + d // 2)))
    return vs
tabu = [0] * (N + 1)
best = []
it = 0
t0 = time.time()
while time.time() - t0 < secs:
    it += 1
    cands = [v for v in rnd.sample(range(1, N + 1), 12) if not ins[v] and tabu[v] <= it]
    if not cands: continue
    scored = [(len(vs), rnd.random(), v, vs) for v, vs in ((v, victims(v)) for v in cands)]
    k, _, v, vs = min(scored)
    if k > 1 and rnd.random() < 0.7: continue
    for u in vs:
        S.discard(u); ins[u] = False; tabu[u] = it + rnd.randint(5, 40)
    # make sure nothing left conflicts (victims picks one per AP, re-check)
    while True:
        more = victims(v)
        if not more: break
        for u in more:
            S.discard(u); ins[u] = False; tabu[u] = it + rnd.randint(5, 40)
    S.add(v); ins[v] = True
    if len(S) > len(best):
        best = sorted(S)
        open(out, "w").write(" ".join(map(str, best)) + "\n")
print("seed", seed, "iterations", it, "best size", len(best))
