#!/usr/bin/env python3
"""Mathematics behind result R38 on the site (Frenkel-Reshetikhin q-alg/9708006, Appendix C, type A_l), re-derived:
C(q,t)_ij = (q/t + t/q) delta_ij - (adjacency)_ij,  M = C^-1 (D = 1 in type A).  Compared with the closed formula
R38 reports as printed,  M_ij = (x^i - x^-i)(x^{l+1-j} - x^{-(l+1-j)}) / (x^{l+1} - x^{-(l+1)}),  x = q/t,  i <= j,
and with the same divided by (x - 1/x).  I have not read the paper's page; only the algebra is checked here."""
import sys
import sympy as sp

x = sp.symbols("x")
ok = True
for l in range(1, 7):
    C = sp.Matrix(l, l, lambda i, j: x + 1 / x if i == j else (-1 if abs(i - j) == 1 else 0))
    M = C.inv()
    f = lambda i, j: (x**i - x**-i) * (x**(l + 1 - j) - x**-(l + 1 - j)) / (x**(l + 1) - x**-(l + 1))
    pr = all(sp.simplify(M[i - 1, j - 1] - f(min(i, j), max(i, j))) == 0 for i in range(1, l + 1) for j in range(1, l + 1))
    fx = all(sp.simplify(M[i - 1, j - 1] - f(min(i, j), max(i, j)) / (x - 1 / x)) == 0 for i in range(1, l + 1) for j in range(1, l + 1))
    print("A_%d: formula as reported equals C^-1: %s ; after dividing by (q/t - t/q): %s" % (l, pr, fx))
    ok = ok and (not pr) and fx
print("agrees with R38 for A_1..A_6:", ok)
sys.exit(0 if ok else 1)
