#!/usr/bin/env python3
"""Own-code re-check of the shared log's R7: Example 6.8 of arXiv:1308.3444v4
prints, for F = -x+_{1,-r} k_1 (r > 0),
    x-_{1,0} F = q^2 F x-_{1,0} + phi^-_{1,-r} k_1 .
Tested on the KR modules of Example 3.12 (k <= 3, r <= 3), symbolic in q, a."""
import sympy as sp
from check_sl2 import q, a, D, kr_xp, kr_xm, kr_phi, coeff_plus, coeff_minus, is_zero

printed_ok, fixed_ok = True, True
for k in range(1, 4):
    K = sp.diag(*[coeff_plus(kr_phi(k, j), 0) for j in range(k + 1)])
    Y = kr_xm(k, 0)
    for r in range(1, 4):
        F = -kr_xp(k, -r) * K
        phim = sp.diag(*[coeff_minus(kr_phi(k, j), -r) for j in range(k + 1)])
        diff = Y * F - q**2 * F * Y
        if not all(is_zero(x) for x in (diff - phim * K)):
            printed_ok = False
        if not all(is_zero(x) for x in (diff + phim * K / D)):
            fixed_ok = False
print("Example 6.8 as printed (+phi^-_{-r} k_1) holds:", printed_ok)
print("with -phi^-_{-r} k_1/(q-1/q) instead:", fixed_ok)
