#!/usr/bin/env python3
"""Frenkel-Mukhin, math/9911112, Lemma 1.1 in type B_l (re-run of the mathematical part of result R37 on the site).
C(q)_ij = (q_i + 1/q_i) delta_ij + (1 - delta_ij) [C_ij]_q, nodes 1..l-1 long (q_i = q^2), node l short.
Checks, for l = 2..6: det C(q) = q^{2l-1} + q^{-(2l-1)};  d1 = q^{2l-1} + q^{-(2l-1)} clears all denominators of
C(q)^-1;  d2 = q^{2l-1} + q^{2l-3} + ... + q^{-(2l-1)} (the arithmetic sum R37 reports as printed) does not.
I have not read the paper's page myself, so only the mathematics is verified here."""
import sys
import sympy as sp

q = sp.symbols("q")
ok = True
for l in range(2, 7):
    C = sp.zeros(l)
    for i in range(l):
        qi = q**2 if i < l - 1 else q
        C[i, i] = qi + 1 / qi
    for i in range(l - 1):
        # Cartan integers: C_{i,i+1} = -1, C_{i+1,i} = -1 between long nodes; last pair: C_{l-1,l} = -1, C_{l,l-1} = -2
        C[i, i + 1] = -1
        C[i + 1, i] = -1 if i + 1 < l - 1 else -(q + 1 / q)
    det = sp.factor(C.det())
    d1 = q**(2 * l - 1) + q**(-(2 * l - 1))
    d2 = sum(q**k for k in range(-(2 * l - 1), 2 * l, 2))
    inv = C.inv()
    laurent = lambda d: all(sp.denom(sp.cancel(sp.together(inv[i, j] * d))).is_monomial if hasattr(sp.denom(sp.cancel(sp.together(inv[i, j] * d))), "is_monomial")
                            else sp.Poly(sp.denom(sp.cancel(sp.together(inv[i, j] * d))), q).is_monomial for i in range(l) for j in range(l))
    a, b, c = sp.simplify(det - d1) == 0, laurent(d1), laurent(d2)
    print("B_%d: det C(q) = q^%d + q^-%d: %s ; that d clears C(q)^-1: %s ; the arithmetic-sum d clears it: %s" % (l, 2 * l - 1, 2 * l - 1, a, b, c))
    ok = ok and a and b and not c
print("matches R37's mathematics for l = 2..6:", ok)
sys.exit(0 if ok else 1)
