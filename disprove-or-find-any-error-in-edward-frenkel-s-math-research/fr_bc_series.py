#!/usr/bin/env python3
"""Frenkel-Reshetikhin, math/9810055v5, Sections 5.4.2 (B_l) and 5.4.3 (C_l): closed formulas for the terms of
chi_q of the first fundamental representation against the recursive form printed below them, l = 2..9.
A_{i,a} = Y_{i,a q_i} Y_{i,a/q_i} prod_{I_ji=1} Y_{j,a}^-1 prod_{I_ji=2} Y_{j,aq}^-1 Y_{j,a/q}^-1 (eq. "express"),
B_l: nodes 1..l-1 long (q_i = q^2), node l short;  C_l: nodes 1..l-1 short, node l long (q_l = q^2)."""
import sys


def mul(m, n, sign=1):
    out = dict(m)
    for k, v in n.items():
        out[k] = out.get(k, 0) + sign * v
    return {k: v for k, v in out.items() if v != 0}


Y = lambda i, s, p=1: {} if i == 0 else {(i, s): p}


def A(typ, l, i, s):
    d = (2 if i < l else 1) if typ == "B" else (1 if i < l else 2)
    out = {(i, s + d): 1, (i, s - d): 1}
    for j in (i - 1, i + 1):
        if 1 <= j <= l:
            dj = (2 if j < l else 1) if typ == "B" else (1 if j < l else 2)
            # I_ji = -C_ji = -2(a_j,a_i)/(a_j,a_j); (a_j,a_i) = -max(d_i,d_j) for neighbours here
            Iji = max(d, dj) // dj
            out = mul(out, {(j, s): -1} if Iji == 1 else {(j, s + 1): -1, (j, s - 1): -1})
    return out


def run(typ, l):
    closed, rec = {}, {1: Y(1, 0)}
    if typ == "B":
        for i in range(1, l):
            closed[i] = mul(Y(i, 2 * i - 2), Y(i - 1, 2 * i, -1))
            closed[-i] = mul(Y(i - 1, 4 * l - 2 * i - 2), Y(i, 4 * l - 2 * i, -1))
        closed[l] = mul(mul(Y(l, 2 * l - 3), Y(l, 2 * l - 1)), Y(l - 1, 2 * l, -1))
        closed[0] = mul(Y(l, 2 * l - 3), Y(l, 2 * l + 1, -1))
        closed[-l] = mul(mul(Y(l - 1, 2 * l - 2), Y(l, 2 * l - 1, -1)), Y(l, 2 * l + 1, -1))
        for i in range(2, l + 1):
            rec[i] = mul(rec[i - 1], A(typ, l, i - 1, 2 * i - 2), -1)
        rec[0] = mul(rec[l], A(typ, l, l, 2 * l), -1)
        rec[-l] = mul(rec[0], A(typ, l, l, 2 * l - 2), -1)
        for i in range(l - 1, 0, -1):
            rec[-i] = mul(rec[-(i + 1)], A(typ, l, i, 2 * (2 * l - i - 1)), -1)
    else:
        for i in range(1, l + 1):
            closed[i] = mul(Y(i, i - 1), Y(i - 1, i, -1))
            closed[-i] = mul(Y(i - 1, 2 * l - i + 2), Y(i, 2 * l - i + 3, -1))
        for i in range(2, l + 1):
            rec[i] = mul(rec[i - 1], A(typ, l, i - 1, i - 1), -1)
        rec[-l] = mul(rec[l], A(typ, l, l, l + 1), -1)
        for i in range(l - 1, 0, -1):
            rec[-i] = mul(rec[-(i + 1)], A(typ, l, i, 2 * l - i + 2), -1)
    return [J for J in closed if closed[J] != rec[J]]


ok = True
for typ in "BC":
    for l in range(2, 10):
        bad = run(typ, l)
        print("%s_%d: closed formulas differing from the printed recursion: %s" % (typ, l, bad))
        ok = ok and not bad
print("B_l and C_l closed formulas agree with their recursions for l = 2..9:", ok)
sys.exit(0 if ok else 1)
