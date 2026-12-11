#!/usr/bin/env python3
"""Attempt to falsify the Baxter polynomiality theorem (Theorem 5.9 [catOpol] /
Theorem 5.11) of arXiv:1308.3444v4 on MULTI-SITE sl2 chains, where no closed
formula is printed.

The last example of the paper gives the twisted transfer matrix of V = R^+_{1,1}
as an operator:
  t_V(z,u) = sum_r ((q-1/q) z)^r/[r]! sum_{m>=r} u^{2m} [m choose r] q^{r(3-r)/2 - rm}
             (x-_0)^r T_1(z) (x+_{-1} k_1)^r k_1^{-m}.
On W = L(Y_{1,c_1/q}) (x) ... (x) L(Y_{1,c_n/q}) everything is built from Chevalley
generators and the coproduct (as in theorem_517_attack.py), with exact rational
q, c_i and v = u^2.  Claims tested on each weight space of height d:
  (a) f(z)^-1 t_V(z,u) is a polynomial in z of degree <= d (coefficients of z^k,
      d < k <= ORDER, vanish exactly) and has degree exactly d;
  (b) for d = 1: the roots w of det(B_0 + B_1 w) are exactly the solutions of the
      Bethe equation (5.24):  v prod_j q (w - b_j/q)/(w - b_j q) = 1,  b_j = c_j/q.
"""
import sys
import sympy as sp
from functools import reduce

ORDER = 7


def run(qv, cs, vv):
    q = sp.Rational(qv); v = sp.Rational(vv)
    n = len(cs); N = 2**n; D = q - 1 / q
    E = sp.Matrix([[0, 1], [0, 0]]); F = sp.Matrix([[0, 0], [1, 0]]); K = sp.diag(q, 1 / q); I2 = sp.eye(2)
    kron = lambda ms: reduce(sp.kronecker_product, ms)
    f1 = sum((kron([I2] * i + [F] + [K.inv()] * (n - i - 1)) for i in range(n)), sp.zeros(N))
    f0 = sum((kron([I2] * i + [E * K / sp.Rational(cs[i])] + [K] * (n - i - 1)) for i in range(n)), sp.zeros(N))
    Kt = kron([K] * n)
    h1 = q**2 * f0 * f1 - f1 * f0
    xp = [None, f0 * Kt.inv()]
    for r in range(1, ORDER):
        xp.append((h1 * xp[r] - xp[r] * h1) / (q + 1 / q))
    phi = [Kt.inv()] + [-D * (xp[m] * f1 - f1 * xp[m]) for m in range(1, ORDER + 1)]
    Z = lambda: [sp.zeros(N) for _ in range(ORDER + 1)]

    def mul(A, B):
        C = Z()
        for i, a in enumerate(A):
            if a.is_zero_matrix:
                continue
            for j, b in enumerate(B):
                if i + j <= ORDER:
                    C[i + j] += a * b
        return C
    X = [sp.zeros(N)] + [Kt * p for p in phi[1:]]
    L = Z(); P = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    for k in range(1, ORDER + 1):
        P = mul(P, X); L = [l + sp.Rational((-1)**(k + 1), k) * p for l, p in zip(L, P)]
    qn = lambda m: (q**m - q**-m) / D
    qf = lambda m: sp.prod([qn(i) for i in range(1, m + 1)])
    Ex = [sp.zeros(N)] + [(-L[m] / D) / (qn(m) * (q**m + q**-m)) for m in range(1, ORDER + 1)]
    T = [sp.eye(N)] + [sp.zeros(N)] * ORDER; P = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    for k in range(1, ORDER + 1):
        P = mul(P, Ex); T = [t + p / sp.factorial(k) for t, p in zip(T, P)]
    g = [t[0, 0] for t in T]
    ginv = [sp.Integer(1)]
    for k in range(1, ORDER + 1):
        ginv.append(-sum(g[i] * ginv[k - i] for i in range(1, k + 1)))
    Tn = [sum((ginv[i] * T[k - i] for i in range(k + 1)), sp.zeros(N)) for k in range(ORDER + 1)]

    def geom(xv, r):                       # sum_{m>=r} [m choose r] x^m
        return xv**r / sp.prod([(1 - xv * q**(r - 2 * i)) for i in range(r + 1)])
    A = xp[1] * Kt                         # x+_{-1} k_1
    S = Z()
    for r in range(0, n + 1):
        G = sp.diag(*[geom(v * q**(-r) / Kt[i, i], r) for i in range(N)])   # sum over m of v^m [m r] q^{-rm} k^{-m}
        left, right = f1**r, A**r * G
        pref = D**r / qf(r) * q**sp.Rational(r * (3 - r), 2)
        for k in range(ORDER + 1 - r):
            S[k + r] += pref * left * Tn[k] * right
    ok = True
    for d in range(n + 1):
        idx = [i for i in range(N) if bin(i).count("1") == d]
        B = [s.extract(idx, idx) for s in S]
        high = all(b.is_zero_matrix for b in B[d + 1:]); top = not B[d].is_zero_matrix
        msg = ""
        if d == 1:
            wv = sp.symbols("w")
            det = sp.Poly(sp.expand((B[0] + B[1] * wv).det()), wv)
            bs = [sp.Rational(c) / q for c in cs]
            bae = sp.Poly(sp.expand(v * q**n * sp.prod([(wv - b / q) for b in bs]) - sp.prod([(wv - b * q) for b in bs])), wv)
            prop = sp.cancel(det.as_expr() * bae.LC() - bae.as_expr() * det.LC()) == 0
            ok = ok and prop
            msg = " ; roots of Q = solutions of Bethe equation (5.24): %s" % prop
        if len(idx) == 1 and d >= 1:
            # multi-magnon test on a one-dimensional weight space: the TQ numerator of Example 5.13(i),
            #   prod_j (z - b_j/q) Q(z/q^2) + v^-1 q^{-n-2d} prod_j (z - b_j q) Q(z q^2),  must be divisible by Q(z)
            wv = sp.symbols("w")
            Qp = sum(B[k][0, 0] * wv**k for k in range(d + 1))
            bs = [sp.Rational(c) / q for c in cs]
            num = sp.prod([(wv - b / q) for b in bs]) * Qp.subs(wv, wv / q**2) + q**(-n - 2 * d) / v * sp.prod([(wv - b * q) for b in bs]) * Qp.subs(wv, wv * q**2)
            rem = sp.rem(sp.Poly(sp.expand(num), wv), sp.Poly(sp.expand(Qp), wv)).as_expr()
            ok = ok and rem == 0
            msg += " ; %d-magnon TQ remainder is 0: %s" % (d, rem == 0)
        ok = ok and high and top
        print("   q=%s c=%s v=%s ht=%d dim=%d: polynomial of degree <= ht: %s ; degree exactly ht: %s%s" % (qv, cs, vv, d, len(idx), high, top, msg))
    return ok


def main():
    cases = [("2", ["2"], "1/5"), ("2", ["1", "1"], "1/5"), ("2", ["1", "4"], "1/7"), ("3", ["1", "5"], "2/11"),
             ("3", ["1", "1", "1"], "1/5"), ("2", ["1", "4", "16"], "1/3"), ("3/2", ["2", "7", "1/3"], "1/9"),
             ("2", ["1", "1", "4", "4"], "1/5")]
    allok = True
    for c in cases:
        allok = run(*c) and allok
    print("Baxter polynomiality and the Bethe equations hold in every tested case:", allok)
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
