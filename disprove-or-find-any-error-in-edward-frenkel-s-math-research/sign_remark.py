#!/usr/bin/env python3
"""Frenkel-Hernandez, arXiv:1606.05301v3, Section 5, after their Bethe equations
        (BAE)   v_i^-2 prod_j Q_j(w q^{B_ij}) / Q_j(w q^{-B_ij}) = -1
say that (BAE) "is equivalent to formula (5.8) of [FH] (note that an overall minus sign is missing in that formula)".
[FH] = arXiv:1308.3444; its Bethe equations are (5.23), and (5.24) for sl2:
        v prod_j q^{r_j} (w_k - b_j q^{-r_j})/(w_k - b_j q^{r_j}) = prod_{s != k} q^2 (w_k - w_s q^-2)/(w_k - w_s q^2).

Test of the sign on the one explicit eigenvalue the 2013 paper writes down: Section 5.7, W = W_{N, q^{1-2N}},
eigenvector w_j, with the printed Baxter polynomial Q_1(z,u) (imported from check_sl2.py, where it is shown to
satisfy the TQ relation of Example 5.13(i)).  Here b q^{-N} = q^{-2N}, b q^N = 1.
For j = 1, 2, 3 and N <= 4 the roots of Q_1 are computed to 40 digits and
        LHS/RHS of (5.24)   is evaluated as printed (expected +1; a missing overall minus sign would give -1).
Also shown: where the -1 of the 2016 form comes from.  With Q(u) = prod_s (w_s - u) INCLUDING s = k,
        Q(w_k q^2)/Q(w_k q^-2) = (-q^2) * prod_{s != k} q^4 (w_k - w_s q^-2)/(w_k - w_s q^2),
so the s = k factor (1 - q^2)/(1 - q^-2) = -q^2 carries the sign; once it is removed, as in (5.23)/(5.24),
no minus sign is left."""
import sys
import sympy as sp
from check_sl2 import Q1, q, v, z

q0, v0 = sp.Rational(3, 2), sp.Rational(1, 7)
ok = True
for N in range(1, 5):
    for j in range(1, min(N, 3) + 1):
        pol = sp.Poly(sp.numer(sp.together(Q1(N, j).subs({q: q0, v: v0}))), z)
        roots = [sp.N(r, 40) for r in sp.Poly(pol, z).nroots(n=40, maxsteps=200)]
        worst_plus = 0; worst_minus = 0
        for k, w in enumerate(roots):
            lhs = v0 * q0**N * (w - q0**(-2 * N)) / (w - 1)
            rhs = sp.prod([q0**2 * (w - ws / q0**2) / (w - ws * q0**2) for s, ws in enumerate(roots) if s != k])
            worst_plus = max(worst_plus, abs(sp.N(lhs / rhs - 1, 30))); worst_minus = max(worst_minus, abs(sp.N(lhs / rhs + 1, 30)))
        good = worst_plus < sp.Float("1e-25") and worst_minus > 1
        ok = ok and good and len(roots) == j
        print("N=%d j=%d: %d roots ; (5.24) as printed: |LHS/RHS - 1| = %s ; with an extra overall minus sign: |LHS/RHS + 1| = %s"
              % (N, j, len(roots), sp.N(worst_plus, 3), sp.N(worst_minus, 3)))
w, w1, w2, Q = sp.symbols("w w1 w2 Q")
full = sp.prod([(r - w * q**2) / (r - w / q**2) for r in (w, w1, w2)])
rest = sp.prod([q**4 * (w - r / q**2) / (w - r * q**2) for r in (w1, w2)])
ident = sp.simplify(full / rest + q**2) == 0
print("Q(w q^2)/Q(w q^-2) with the s = k factor  =  (-q^2) * prod_{s != k} q^4 (w - w_s/q^2)/(w - w_s q^2):", ident)
ok = ok and ident
print("(5.24) holds with the printed sign on all cases and fails with an extra minus sign:", ok)
sys.exit(0 if ok else 1)
