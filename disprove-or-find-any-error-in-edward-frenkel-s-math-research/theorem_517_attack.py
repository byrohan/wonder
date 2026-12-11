#!/usr/bin/env python3
"""Attempt to falsify Theorem 5.17 [jordan] of arXiv:1308.3444v4 in rank one:

  on a weight space W_lambda of a tensor product W of simple finite-dimensional
  modules,  f(z)^-1 T_1(z)  is a POLYNOMIAL in z of degree ht(omega - lambda),
  T_1(z) = exp( sum_{m>0} z^m h_{1,-m} / ([m]_q (q^m + q^-m)) ).

W = L(Y_{1,c_1/q}) (x) ... (x) L(Y_{1,c_n/q}) with exact rational q and c_i
(including coinciding and resonant c_i, where W is not simple / not semisimple).
Everything is built from the Chevalley generators and the paper's coproduct only:
  x^-_0 = f_1, x^+_{-1} = f_0 k^-1, h_{-1} = q^2 f_0 f_1 - f_1 f_0,
  x^+_{-r-1} = [h_{-1}, x^+_{-r}]/[2],  phi^-_{-m} = -(q-1/q)[x^+_{-m}, x^-_0],
  phi^-(z) = k^-1 exp(-(q-1/q) sum_m h_{-m} z^-m).
Series are truncated at order ORDER; "polynomial of degree d" is tested as: all
coefficients of z^k, d < k <= ORDER, vanish exactly, and the z^d coefficient is nonzero.
"""
import sys
import sympy as sp
from functools import reduce

ORDER = 7


def run(qv, cs):
    q = sp.Rational(qv)
    n = len(cs)
    D = q - 1 / q
    E = sp.Matrix([[0, 1], [0, 0]]); F = sp.Matrix([[0, 0], [1, 0]]); K = sp.diag(q, 1 / q); I2 = sp.eye(2)
    kron = lambda ms: reduce(sp.kronecker_product, ms)
    f1 = sum((kron([I2] * i + [F] + [K.inv()] * (n - i - 1)) for i in range(n)), sp.zeros(2**n))
    f0 = sum((kron([I2] * i + [E * K / sp.Rational(cs[i])] + [K] * (n - i - 1)) for i in range(n)), sp.zeros(2**n))
    Kt = kron([K] * n)
    N = 2**n
    h1 = q**2 * f0 * f1 - f1 * f0
    xp = [None, f0 * Kt.inv()]
    for r in range(1, ORDER):
        xp.append((h1 * xp[r] - xp[r] * h1) / (q + 1 / q))
    phi = [Kt.inv()] + [-D * (xp[m] * f1 - f1 * xp[m]) for m in range(1, ORDER + 1)]

    def mul(A, B):
        C = [sp.zeros(N) for _ in range(ORDER + 1)]
        for i, a in enumerate(A):
            if a.is_zero_matrix:
                continue
            for j, b in enumerate(B):
                if i + j <= ORDER:
                    C[i + j] += a * b
        return C
    X = [sp.zeros(N)] + [Kt * p for p in phi[1:]]             # K phi^-(z) - 1, in t = 1/z
    L = [sp.zeros(N) for _ in range(ORDER + 1)]
    P = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    for k in range(1, ORDER + 1):
        P = mul(P, X)
        L = [l + sp.Rational((-1)**(k + 1), k) * p for l, p in zip(L, P)]
    h = [None] + [-L[m] / D for m in range(1, ORDER + 1)]
    assert (h[1] - h1).is_zero_matrix, "h_{-1} cross-check failed"
    qn = lambda m: (q**m - q**-m) / D
    Ex = [sp.zeros(N)] + [h[m] / (qn(m) * (q**m + q**-m)) for m in range(1, ORDER + 1)]
    T = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    P = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    for k in range(1, ORDER + 1):
        P = mul(P, Ex)
        T = [t + p / sp.factorial(k) for t, p in zip(T, P)]
    g = [t[0, 0] for t in T]                                   # eigenvalue on the highest vector
    ginv = [sp.Integer(1)]
    for k in range(1, ORDER + 1):
        ginv.append(-sum(g[i] * ginv[k - i] for i in range(1, k + 1)))
    S = [sum((ginv[i] * T[k - i] for i in range(k + 1)), sp.zeros(N)) for k in range(ORDER + 1)]
    ok = True
    for d in range(n + 1):
        idx = [i for i in range(N) if bin(i).count("1") == d]
        blocks = [s.extract(idx, idx) for s in S]
        high = all(b.is_zero_matrix for b in blocks[d + 1:])
        top = not blocks[d].is_zero_matrix
        jordan = any(blocks[k][i, j] != 0 for k in range(ORDER + 1) for i in range(len(idx)) for j in range(len(idx)) if i != j)
        if not (high and top):
            ok = False
        print("   q=%s c=%s  ht=%d dim=%d : coefficients above degree vanish: %s ; degree exactly ht: %s ; off-diagonal part present: %s"
              % (qv, cs, d, len(idx), high, top, jordan))
    return ok


def main():
    cases = [("2", ["1", "1"]), ("2", ["1", "4"]), ("3", ["1", "1", "1"]), ("2", ["1", "4", "16"]),
             ("2", ["1", "1/4", "5"]), ("3/2", ["2", "7", "1/3"]), ("2", ["1", "1", "4", "4"]), ("3", ["1", "9", "81", "5"])]
    allok = True
    for qv, cs in cases:
        allok = run(qv, cs) and allok
    print("Theorem 5.17 holds in every tested case:", allok)
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
