#!/usr/bin/env python3
"""Frenkel-Mukhin, math/9911112v3, Lemma 1.1, tested directly: with the listed d(q) (B_l corrected to
q^{2l-1} + q^{-(2l-1)}), is every entry of C(q)^-1 * d(q) a Laurent polynomial with non-negative integer
coefficients, invariant under q -> 1/q, of degree < deg d(q)?  Types A, B, C, D, E6, E7, E8, F4, G2.
Also reports whether det C(q) itself (a divisor of d) would already satisfy the non-negativity claim."""
import sys
import sympy as sp
from fm_lemma11_all import cartan, printed, qn, q


def E(l):
    C = sp.zeros(l)
    for i in range(l):
        C[i, i] = 2
    for i, j in [(k, k + 1) for k in range(l - 2)] + [(2, l - 1)]:      # chain 1..l-1, extra node attached to node 3
        C[i, j] = C[j, i] = -1
    return C, [1] * l


def laurent_coeffs(expr):
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    den = sp.Poly(den, q)
    if not den.is_monomial:
        return None
    k = den.degree()
    return {m[0] - k: c / den.LC() for m, c in sp.Poly(num, q).terms()}


ok_all = True
cases = [("A", l) for l in range(1, 7)] + [("B", l) for l in range(2, 6)] + [("C", l) for l in range(2, 6)] + \
        [("D", l) for l in range(4, 7)] + [("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)]
for typ, l in cases:
    C, d = E(l) if typ == "E" else cartan(typ, l)
    Cq = sp.Matrix(l, l, lambda i, j: q**d[i] + q**-d[i] if i == j else qn(C[i, j]))
    dq = {"B": q**(2 * l - 1) + q**(1 - 2 * l)}.get(typ) or \
         ({6: (q**2 + 1 + q**-2) * (q**6 + q**-6), 7: (q + 1 / q) * (q**9 + q**-9), 8: (q + 1 / q) * (q**15 + q**-15)}[l] if typ == "E" else printed(typ, l))
    degd = max(laurent_coeffs(dq))
    det = sp.cancel(Cq.det())
    inv = Cq.inv()

    def claims(dd, bound):
        for i in range(l):
            for j in range(l):
                c = laurent_coeffs(inv[i, j] * dd)
                if c is None or any(v < 0 or not v.is_integer for v in c.values()):
                    return False
                if any(c.get(-k, 0) != v for k, v in c.items()) or max(c) >= bound:
                    return False
        return True
    a = claims(dq, degd)
    b = claims(det, max(laurent_coeffs(det))) if sp.simplify(det - dq) != 0 else None
    print("%s_%d: lemma's claims hold with the listed d(q)%s: %s ; det C(q) differs from d(q): %s%s"
          % (typ, l, " (B_l corrected)" if typ == "B" else "", a, b is not None, "" if b is None else " and would also satisfy them: %s" % b))
    ok_all = ok_all and a
print("Lemma 1.1 holds in all cases tested:", ok_all)
sys.exit(0 if ok_all else 1)
