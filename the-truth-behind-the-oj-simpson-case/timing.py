"""Closed intervals on event-time differences, with exact consistency checks."""
from dataclasses import dataclass
from itertools import combinations
from math import inf

@dataclass(frozen=True)
class Rule:
    name: str
    start: str
    end: str
    lo: int | float = -inf
    hi: int | float = inf
    source: str = 'structure'

def project(rules, start, end):
    """Tight lower/upper bounds on end - start, or None for a negative cycle.

    Each interval is two directed upper bounds. For feasible networks,
    shortest paths give attainable extrema of a single difference. An
    unconnected direction has no finite bound. Uses integer inputs here.
    """
    nodes = sorted({start,end} | {x for r in rules for x in (r.start,r.end)})
    dist = {x: {y: (0 if x==y else inf) for y in nodes} for x in nodes}
    for r in rules:
        dist[r.start][r.end] = min(dist[r.start][r.end], r.hi)
        dist[r.end][r.start] = min(dist[r.end][r.start], -r.lo)
    for k in nodes:
        for i in nodes:
            if dist[i][k] == inf:
                continue
            for j in nodes:
                cost = dist[i][k]+dist[k][j]
                if cost<dist[i][j]:
                    dist[i][j] = cost
        if any(dist[x][x]<0 for x in nodes):
            return None
    return -dist[end][start], dist[start][end]

def conflicts(rules):
    """All inclusion-minimal incompatible rule sets. For small audits only."""
    bad=[]
    for size in range(1,len(rules)+1):
        for indices in combinations(range(len(rules)),size):
            selected=set(indices)
            if any(x<=selected for x in bad):
                continue
            if project([rules[i] for i in indices], 'zero','zero') is None:
                bad.append(selected)
    return [[rules[i].name for i in sorted(s)] for s in bad]

def label(v):
    if abs(v)==inf:
        return 'unbounded'
    h,s=divmod(v+22*3600,3600)
    m,s=divmod(s,60)
    return f'{h%24:02}:{m:02}:{s:02}'

def window(rules, event):
    bounds=project(rules,'zero',event)
    return 'infeasible' if bounds is None else list(map(label,bounds))
