#!/usr/bin/env python3
"""Formula (5.22) [ai] of arXiv:1308.3444v4 prints
    a_i = prod_{j in I} q_j^{-(C^-1)_{j,i} omega(alpha_i^vee)} .
The proof of Theorem 5.11 defines a_i as the eigenvalue of ktilde_i^{-1} on the
highest weight vector w (weight omega), with ktilde_i = prod_j k_j^{(C^-1)_{j,i}}
(Example 5.3) and k_j w = q_j^{omega(alpha_j^vee)} w.  That gives
    a_i = prod_j q_j^{-(C^-1)_{j,i} omega(alpha_j^vee)}      (alpha_j, not alpha_i).
Test: since k_i = prod_j ktilde_j^{C_{j,i}}, the numbers a_i must satisfy
    prod_j a_j^{-C_{j,i}} = q_i^{omega(alpha_i^vee)}   (eigenvalue of k_i),
which is also what Example 5.13(ii) uses (coefficient q^{-deg P_1} for sl3).
Exponents of q are compared exactly with rationals."""
from fractions import Fraction as Fr
import itertools


def inv(C):
    n = len(C)
    M = [[Fr(C[i][j]) for j in range(n)] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c:
                M[r] = [x - M[r][c] * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def test(name, C, d):
    n = len(C)
    Ci = inv(C)
    ok_printed = ok_fixed = True
    for lam in itertools.product(range(0, 3), repeat=n):      # omega(alpha_j^vee) = lam[j]
        for variant in ("printed", "fixed"):
            # exponent of q in a_i
            a = [sum(-d[j] * Ci[j][i] * (lam[i] if variant == "printed" else lam[j]) for j in range(n)) for i in range(n)]
            good = all(sum(-C[j][i] * a[j] for j in range(n)) == d[i] * lam[i] for i in range(n))
            if variant == "printed" and not good:
                ok_printed = False
            if variant == "fixed" and not good:
                ok_fixed = False
    print("%-4s (5.22) as printed reproduces the k_i eigenvalues: %s ; with alpha_j^vee: %s" % (name, ok_printed, ok_fixed))


test("sl2", [[2]], [1])
test("sl3", [[2, -1], [-1, 2]], [1, 1])
test("B2", [[2, -1], [-2, 2]], [2, 1])
test("G2", [[2, -1], [-3, 2]], [3, 1])
# sl3, omega = omega_1 (deg P_1 = 1, deg P_2 = 0): a_1 printed q^-1, fixed q^(-2/3)
Ci = inv([[2, -1], [-1, 2]])
print("sl3, omega=omega_1: printed a_1 = q^%s, fixed a_1 = q^%s" % (-(Ci[0][0] + Ci[1][0]) * 1, -Ci[0][0]))
