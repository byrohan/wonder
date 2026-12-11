#!/usr/bin/env python3
"""Frenkel-Reshetikhin, math/9810055v5, Section 5.4.4 (the D_l series): the closed formulas for the 2l terms
Lambda_J of chi_q of the first fundamental representation, against the recursive form printed right below them
("Equivalently, Lambda_1 = Y_{1,a}, Lambda_i = Lambda_{i-1} A_{i-1,aq^{i-1}}^{-1}, ...").
Monomials are dicts {(node, exponent of q): power}; A_{i,a} = Y_{i,aq} Y_{i,a/q} prod_{j ~ i} Y_{j,a}^-1 (D_l is simply laced)."""
import sys


def mul(m, n, sign=1):
    out = dict(m)
    for k, v in n.items():
        out[k] = out.get(k, 0) + sign * v
    return {k: v for k, v in out.items() if v != 0}


def run(l):
    nb = {i: set() for i in range(1, l + 1)}
    for i in range(1, l - 1):
        nb[i].add(i + 1); nb[i + 1].add(i)
    nb[l - 2].add(l); nb[l].add(l - 2)
    A = lambda i, s: mul({(i, s + 1): 1, (i, s - 1): 1}, {(j, s): -1 for j in nb[i]})
    Y = lambda i, s, p=1: {} if i == 0 else {(i, s): p}
    closed = {}
    for i in range(1, l - 1):
        closed[i] = mul(Y(i, i - 1), Y(i - 1, i, -1))
        closed[-i] = mul(Y(i - 1, 2 * l - i - 2), Y(i, 2 * l - i - 1, -1))
    closed[l - 1] = mul(mul(Y(l, l - 2), Y(l - 1, l - 2)), Y(l - 2, l - 1, -1))
    closed[l] = mul(Y(l, l - 2), Y(l - 1, l, -1))
    closed[-l] = mul(Y(l - 1, l - 2), Y(l, l, -1))
    closed[-(l - 1)] = mul(mul(Y(l - 2, l - 1), Y(l - 1, l, -1)), Y(l, l, +1))          # as printed: Y_{l,aq^l} to the power +1
    rec = {1: Y(1, 0)}
    for i in range(2, l + 1):
        rec[i] = mul(rec[i - 1], A(i - 1, i - 1), -1)
    rec[-l] = mul(rec[l - 1], A(l, l - 1), -1)
    rec[-(l - 1)] = mul(rec[-l], A(l - 1, l - 1), -1)
    alt = mul(rec[l], A(l, l - 1), -1)                                                # the second expression printed for it
    for i in range(l - 2, 0, -1):
        rec[-i] = mul(rec[-(i + 1)], A(i, 2 * l - i - 2), -1)
    bad = [J for J in closed if closed[J] != rec[J]]
    fixed = dict(closed); fixed[-(l - 1)] = mul(mul(Y(l - 2, l - 1), Y(l - 1, l, -1)), Y(l, l, -1))
    return bad, all(fixed[J] == rec[J] for J in fixed), alt == rec[-(l - 1)], rec[-1] == Y(1, 2 * l - 2, -1)


ok = True
for l in range(4, 10):
    bad, fixed_ok, alt_ok, end_ok = run(l)
    print("D_%d: closed formulas differing from the printed recursion: %s ; all agree once Y_{l,aq^l} -> Y_{l,aq^l}^-1 in Lambda_{bar(l-1)}: %s ; the two printed recursions for it agree: %s ; last term is Y_{1,aq^{2l-2}}^-1: %s"
          % (l, [("bar%d" % -J) if J < 0 else J for J in bad], fixed_ok, alt_ok, end_ok))
    ok = ok and bad == [-(l - 1)] and fixed_ok and alt_ok and end_ok
print("exactly one closed formula (Lambda_{bar(l-1)}) disagrees with the recursion, by the sign of one exponent:", ok)
sys.exit(0 if ok else 1)
