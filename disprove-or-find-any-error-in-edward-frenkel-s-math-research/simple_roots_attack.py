#!/usr/bin/env python3
"""Section 5.6 of arXiv:1308.3444v4 states an expectation used to derive the
Bethe equations: "each root of Q_i(z,u) has multiplicity one" (roots taken over
the field of series in v).  Attempt to refute it: for the single-site formula of
Section 5.7 (W = W_{N,q^{1-2N}}, eigenvector w_j) compute the discriminant of
Q_1(z,u) in z, symbolically in q and v.  A discriminant that vanishes identically
would be a counterexample.  Also reports whether the discriminant has zeros at
special v (it must, being a non-constant function of v)."""
import sympy as sp
from check_sl2 import Q1, q, z, v

bad = []
for N in range(2, 5):
    for j in range(2, N + 1):
        num = sp.Poly(sp.numer(sp.together(Q1(N, j))), z)
        disc = sp.factor(sp.discriminant(num.as_expr(), z))
        ident = sp.cancel(disc) == 0
        if ident:
            bad.append((N, j))
        vfac = [f for f, _ in sp.factor_list(disc)[1] if f.has(v)]
        print("N=%d j=%d: degree %d, discriminant identically zero: %s ; v-dependent factors of the discriminant: %d"
              % (N, j, num.degree(), ident, len(vfac)))
        if (N, j) == (2, 2):
            print("      N=2, j=2 discriminant factors containing v:", vfac)
print("identically repeated roots found:", bad)
