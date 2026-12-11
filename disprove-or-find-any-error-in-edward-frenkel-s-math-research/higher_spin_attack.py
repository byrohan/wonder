#!/usr/bin/env python3
"""Same attack as theorem_517_attack.py and theorem_59_attack.py, but on chains whose
sites are KR modules W_{R, c q^{1-2R}} of arbitrary spin (Example 3.12 with a = c),
including mixed spins and resonant parameters.  Exact rationals throughout.
Tested on every weight space of depth d:
  (J) Theorem 5.17: f^-1 T_1(z) is a polynomial of degree exactly d;
  (B) Theorems 5.9/5.11: f^-1 t_{R^+}(z,u) is a polynomial of degree exactly d;
  (E) d = 1: det(B_0 + B_1 w) is proportional to the Bethe polynomial of (5.24),
        v prod_j q^{R_j}(w - b_j q^{-R_j}) - prod_j (w - b_j q^{R_j}),   b_j = c_j q^{-R_j};
  (P) d = 1: Proposition 5.7, det of f^-1 T_1(z) equals prod_i (1 - z/c_i)  (folded into flag E);
  (C) Theorem 5.3: the coefficients of t_{R^+}(z,u) commute with each other; those of T_1(z) too;
  (O) every weight space of dimension > 1: operator TQ relation (Bethe equations for all eigenvalues), in flag E;
  (Q) one-dimensional spaces: TQ numerator of Example 5.13(i) divisible by Q."""
import sys
import sympy as sp
from functools import reduce

ORDER = 8


def run(qv, sites, vv):
    q = sp.Rational(qv); v = sp.Rational(vv); D = q - 1 / q
    qn = lambda m: (q**m - q**-m) / D
    qf = lambda m: sp.prod([qn(i) for i in range(1, m + 1)])
    kron = lambda ms: reduce(sp.kronecker_product, ms)
    Fs, F0s, Ks, depth = [], [], [], [0]
    for (R, c) in sites:
        c = sp.Rational(c)
        Fm = sp.zeros(R + 1); Xp = sp.zeros(R + 1)
        for j in range(R):
            Fm[j + 1, j] = qn(j + 1) * qn(R - j)                 # x-_0
        for j in range(1, R + 1):
            Xp[j - 1, j] = q**(2 * j - 2) / c                    # x+_{-1}
        Km = sp.diag(*[q**(R - 2 * j) for j in range(R + 1)])
        Fs.append(Fm); F0s.append(Xp * Km); Ks.append(Km)
        depth = [d + j for d in depth for j in range(R + 1)]
    n = len(sites); N = len(depth); I = [sp.eye(R + 1) for (R, _) in sites]
    f1 = sum((kron(I[:i] + [Fs[i]] + [K.inv() for K in Ks[i + 1:]]) for i in range(n)), sp.zeros(N))
    f0 = sum((kron(I[:i] + [F0s[i]] + Ks[i + 1:]) for i in range(n)), sp.zeros(N))
    Kt = kron(Ks)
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
    Ex = [sp.zeros(N)] + [(-L[m] / D) / (qn(m) * (q**m + q**-m)) for m in range(1, ORDER + 1)]
    T = [sp.eye(N)] + [sp.zeros(N)] * ORDER; P = [sp.eye(N)] + [sp.zeros(N)] * ORDER
    for k in range(1, ORDER + 1):
        P = mul(P, Ex); T = [t + p / sp.factorial(k) for t, p in zip(T, P)]
    g = [t[0, 0] for t in T]; ginv = [sp.Integer(1)]
    for k in range(1, ORDER + 1):
        ginv.append(-sum(g[i] * ginv[k - i] for i in range(1, k + 1)))
    Tn = [sum((ginv[i] * T[k - i] for i in range(k + 1)), sp.zeros(N)) for k in range(ORDER + 1)]
    geom = lambda xv, r: xv**r / sp.prod([(1 - xv * q**(r - 2 * i)) for i in range(r + 1)])
    A = xp[1] * Kt; S = Z(); dmax = max(depth)
    for r in range(0, min(dmax, ORDER) + 1):
        G = sp.diag(*[geom(v * q**(-r) / Kt[i, i], r) for i in range(N)])
        pref = D**r / qf(r) * q**sp.Rational(r * (3 - r), 2)
        left, right = f1**r, A**r * G
        for k in range(ORDER + 1 - r):
            S[k + r] += pref * left * Tn[k] * right
    # Theorem 5.3 [com]: twisted transfer matrices commute; tested for t_{R^+}(z,u) with itself at different z
    # (okC) and for T_1(z) with itself (okTT).  okCT (t against T_1) is printed for information only:
    # the paper does NOT claim it, and it is false on chains with 2 or more sites, as expected
    # (Drinfeld's Cartan elements are not in the Bethe subalgebra).
    okC = all((S[i] * S[j] - S[j] * S[i]).is_zero_matrix for i in range(ORDER + 1) for j in range(i))
    okCT = all((S[i] * Tn[j] - Tn[j] * S[i]).is_zero_matrix for i in range(ORDER + 1) for j in range(ORDER + 1))
    okTT = all((Tn[i] * Tn[j] - Tn[j] * Tn[i]).is_zero_matrix for i in range(ORDER + 1) for j in range(i))
    Rs = [R for (R, _) in sites]; bs = [sp.Rational(c) * q**(-R) for (R, c) in sites]
    wv = sp.symbols("w"); ok = True; rep = []
    for d in range(0, min(dmax, ORDER - 1) + 1):
        idx = [i for i in range(N) if depth[i] == d]
        Jb = [s.extract(idx, idx) for s in Tn]; Bb = [s.extract(idx, idx) for s in S]
        okJ = all(b.is_zero_matrix for b in Jb[d + 1:]) and not Jb[d].is_zero_matrix
        okB = all(b.is_zero_matrix for b in Bb[d + 1:]) and not Bb[d].is_zero_matrix
        extra = True
        if d == 1:
            # Proposition 5.7: the eigenvalues of f^-1 T_1(z) on depth 1 are (1 - z/c_i), from the l-weights m A_{1,c_i}^-1
            detJ = sp.expand((Jb[0] + Jb[1] * wv).det())
            extra = extra and sp.expand(detJ - sp.prod([(1 - wv / sp.Rational(c)) for (_, c) in sites])) == 0
            det = sp.Poly(sp.expand((Bb[0] + Bb[1] * wv).det()), wv)
            bae = sp.Poly(sp.expand(v * sp.prod([q**R * (wv - b * q**-R) for R, b in zip(Rs, bs)]) - sp.prod([(wv - b * q**R) for R, b in zip(Rs, bs)])), wv)
            extra = extra and sp.cancel(det.as_expr() * bae.LC() - bae.as_expr() * det.LC()) == 0
        if len(idx) == 1 and d >= 1:
            Qp = sum(Bb[k][0, 0] * wv**k for k in range(d + 1))
            num = sp.prod([(wv - b * q**-R) for R, b in zip(Rs, bs)]) * Qp.subs(wv, wv / q**2) + \
                q**(-sum(Rs) - 2 * d) / v * sp.prod([(wv - b * q**R) for R, b in zip(Rs, bs)]) * Qp.subs(wv, wv * q**2)
            extra = extra and sp.rem(sp.Poly(sp.expand(num), wv), sp.Poly(sp.expand(Qp), wv)).as_expr() == 0
        if d >= 1 and len(idx) > 1:
            # operator TQ relation on the whole weight space: with Q(w) = sum_k B_k w^k (commuting matrices),
            #   N(w) = a(w) Q(w/q^2) + v^-1 q^{-sum R - 2d} d(w) Q(w q^2)  must equal  T(w) Q(w), T polynomial,
            # i.e. N(w) adj(Q(w)) is divisible by det Q(w) entrywise.  This is the Bethe equation for all eigenvalues.
            Qm = sp.zeros(len(idx)); Nm = sp.zeros(len(idx))
            aw = sp.prod([(wv - b * q**-R) for R, b in zip(Rs, bs)]); dw = sp.prod([(wv - b * q**R) for R, b in zip(Rs, bs)])
            for k in range(d + 1):
                Qm += Bb[k] * wv**k
                Nm += Bb[k] * (aw * (wv / q**2)**k + q**(-sum(Rs) - 2 * d) / v * dw * (wv * q**2)**k)
            dq = sp.Poly(sp.expand(Qm.det()), wv)
            prod_ = (Nm * Qm.adjugate()).applyfunc(sp.expand)
            tq = dq.degree() == d * len(idx) and all(sp.rem(sp.Poly(e, wv), dq).as_expr() == 0 for e in prod_)
            extra = extra and tq
        ok = ok and okJ and okB and extra
        rep.append("d=%d(dim %d):%s%s%s" % (d, len(idx), "J" if okJ else "j!", "B" if okB else "b!", "E" if extra else "e!"))
    ok = ok and okC and okTT
    print("   q=%s sites(R,c)=%s v=%s : %s  t-t commute:%s T-T commute:%s t-T commute (not claimed):%s  %s" % (qv, sites, vv, "ALL HOLD" if ok else "FAILURE", okC, okTT, okCT, " ".join(rep)))
    return ok


if __name__ == "__main__":
    cases = [("2", [(2, "1")], "1/5"), ("2", [(3, "1")], "1/7"), ("2", [(2, "1"), (1, "1")], "1/5"), ("2", [(1, "1"), (2, "4")], "1/3"),
             ("3", [(2, "1"), (2, "9")], "2/7"), ("2", [(2, "1"), (2, "1")], "1/5"), ("2", [(3, "1"), (1, "1/4")], "1/9"),
             ("3/2", [(2, "2"), (1, "5"), (1, "5")], "1/4"), ("2", [(1, "1"), (2, "4"), (1, "16")], "1/5")]
    allok = all([run(*c) for c in cases])
    print("Theorems 5.9/5.11/5.17 and the Bethe equations hold in every higher-spin case tested:", allok)
    sys.exit(0 if allok else 1)
