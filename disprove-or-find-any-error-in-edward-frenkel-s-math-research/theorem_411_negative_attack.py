#!/usr/bin/env python3
"""Attempt to falsify Theorem 4.11 [stensor] of arXiv:1308.3444v4 for NEGATIVE prefundamental
representations of sl2:  T = L^-_{1,a} (x) L^-_{1,b}, including b = a q^{+-2}, a q^{+-4}.

L^-_{1,a} is not written out in the paper; it is obtained here from the relations:
  x+_r w_j = a^r q^{2r(1-j)} w_{j-1} (r >= 0),  k w_j = q^{-2j} w_j,
  phi^+(z) w_j = q^{-2j} (1 - q^2 za)/((1 - q^{2-2j} za)(1 - q^{-2j} za))   (highest l-weight 1/(1-za),
  the k -> infinity limit of Example 3.12 as in Hernandez-Jimbo), and then
  [x+_r, x-_s] = phi^+_{r+s}/(q-1/q) forces  x-_s w_j = a^s q^{-2sj} q^{-j}[j+1]/(q-1/q) w_{j+1}  (s >= 1);
  this is verified below for r <= 3, s <= 3 before the test is run.
Same sufficient conditions (C), (S) for simplicity as in theorem_411_attack.py."""
import sys
import sympy as sp

DMAX, KMAX = 7, 4


def run(qv, av, bv):
    q = sp.Rational(qv); a = sp.Rational(av); b = sp.Rational(bv); D = q - 1 / q
    qn = lambda m: (q**m - q**-m) / D
    basis = lambda d: [(i, d - i) for i in range(d + 1)]

    def e1(d):      # T_d -> T_{d-1}
        M = sp.zeros(d, d + 1)
        for c, (i, j) in enumerate(basis(d)):
            if i >= 1:
                M[basis(d - 1).index((i - 1, j)), c] += 1
            if j >= 1:
                M[basis(d - 1).index((i, j - 1)), c] += q**(-2 * i)
        return M

    def e0(d):      # T_d -> T_{d+1}
        M = sp.zeros(d + 2, d + 1)
        # L^-_{1,par}: x-_1 w_j = par q^{-3j}[j+1]/(q-1/q) w_{j+1} (derived in the docstring), k w_j = q^{-2j} w_j
        x = lambda par, j: q**(2 * (j + 1)) * (par * q**(-3 * j) * qn(j + 1) / D)
        for c, (i, j) in enumerate(basis(d)):
            M[basis(d + 1).index((i + 1, j)), c] += x(a, i)
            M[basis(d + 1).index((i, j + 1)), c] += q**(2 * i) * x(b, j)
        return M
    okC = okS = True
    for d in range(1, DMAX + 1):
        # (C): T_d must be spanned by e_0 T_{d-1} together with images coming down from deeper levels;
        # use the stronger span of e_0 T_{d-1} and e_1 e_0 e_0 T_{d-1}
        span = sp.Matrix.hstack(e0(d - 1), e1(d + 1) * e0(d) * e0(d - 1), e1(d + 1) * e1(d + 2) * e0(d + 1) * e0(d) * e0(d - 1))
        if span.rank() < d + 1:
            okC = False
        rows = []
        for k in range(0, KMAX + 1):
            Mk = sp.eye(d + 1)
            for s in range(k):
                Mk = e0(d + s) * Mk
            for s in range(k + 1):
                Mk = e1(d + k - s) * Mk
            rows.append(Mk)
        if sp.Matrix.vstack(*rows).rank() < d + 1:
            okS = False
    print("   q=%s a=%s b=%s : top vector generates T_d for d<=%d: %s ; no candidate submodule vector in T_d, d<=%d: %s" % (qv, av, bv, DMAX, okC, DMAX, okS))
    return okC and okS


def selfcheck(qv, av, J=7):
    q = sp.Rational(qv); a = sp.Rational(av); D = q - 1 / q; z = sp.symbols("z")
    qn = lambda m: (q**m - q**-m) / D
    def xp(r):
        M = sp.zeros(J); 
        for j in range(1, J): M[j - 1, j] = a**r * q**(2 * r * (1 - j))
        return M
    def xm(s_):
        M = sp.zeros(J)
        for j in range(J - 1): M[j + 1, j] = a**s_ * q**(-2 * s_ * j) * q**(-j) * qn(j + 1) / D
        return M
    good = True
    for r in range(0, 4):
        for s_ in range(1, 4):
            C = xp(r) * xm(s_) - xm(s_) * xp(r)
            for j in range(J - 1):
                ph = q**(-2 * j) * (1 - q**2 * z * a) / ((1 - q**(2 - 2 * j) * z * a) * (1 - q**(-2 * j) * z * a))
                co = sp.diff(ph, z, r + s_).subs(z, 0) / sp.factorial(r + s_)
                good = good and sp.simplify(C[j, j] - co / D) == 0
    return good


print("L^- action satisfies the Drinfeld relation:", selfcheck("2", "3"))

cases = [("2", "1", "1"), ("2", "1", "4"), ("2", "1", "1/4"), ("2", "1", "16"), ("2", "1", "1/16"), ("2", "1", "3"), ("3", "2", "18"), ("3/2", "1", "9/4")]
allok = all([run(*c) for c in cases])
print("Theorem 4.11 (negative case) consistent with every test:", allok)
sys.exit(0 if allok else 1)
