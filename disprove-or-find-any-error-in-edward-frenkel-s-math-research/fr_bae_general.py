#!/usr/bin/env python3
"""The general Bethe Ansatz equations of Frenkel-Reshetikhin, math/9810055v5, Section 6.3 ("General case",
TeX label "bae gen"), re-derived from that paper's own conventions.  This is the formula that (5.23) of
Frenkel-Hernandez arXiv:1308.3444v4 repeats.

From Frenkel-Reshetikhin:
  * C_ij = 2(alpha_i,alpha_j)/(alpha_i,alpha_i), B = DC symmetric, q_i = q^{r_i}                        (Section 1)
  * A_{i,a} = Y_{i,a q_i} Y_{i,a/q_i} prod_{I_ji=1} Y_{j,a}^-1 prod_{I_ji=2} Y_{j,aq}^-1 Y_{j,a/q}^-1
              prod_{I_ji=3} Y_{j,aq^2}^-1 Y_{j,a}^-1 Y_{j,a/q^2}^-1                                       (eq. "express")
  * Hypothesis: Y_{i,a} -> [root-free part](za) * prod_k (za - w_k q_i)/(za - w_k/q_i); the equations say that
    the residues of the terms of M and M A_{i,a q_i}^{-1} at z = w a^-1 q_i^-1 cancel.
Printed right side:  -q^N prod_{s != k} (w - w_s q_i^-2)/(w - w_s q_i^2) * prod_{l != i} prod_s (w - y q^{-C_li})/(w - y q^{C_li}).
The script solves the residue condition for M = Y_{i,a}, x = za, and compares its dependence on the roots with
the printed product and with the same product with C_li replaced by B_li."""
import sys
import sympy as sp
from bae_nonsimplylaced import TYPES, q

w = sp.symbols("w")
ok = True
bad = 0
print("type node | printed = residue condition up to a root-free factor | with B_li")
for name, (C, d) in TYPES.items():
    n = len(d)
    for i in range(n):
        qi = q**d[i]
        others = [sp.symbols("w_1")]
        roots = {l: [sp.symbols("y%d_%d" % (l + 1, s)) for s in range(2)] for l in range(n) if l != i}
        Y = lambda rts, qj, x: sp.prod([(x - r * qj) / (x - r / qj) for r in rts])     # hypothesis, root part, argument x = z*a'
        # x = za.  [M] = G(x) (x - w q_i)/(x - w/q_i) * Y(others)      (pole at x = w/q_i)
        # [M A_{i,aq_i}^-1] = [M] * 1/(Y_{i,a} Y_{i,a q_i^2}) * neighbours at a q_i (and a q_i q^{+-1}, ...)
        x = sp.symbols("x")
        nb = sp.Integer(1)
        for j in roots:
            if C[j][i] == 0:
                continue
            for sft in {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[C[j][i]]:
                nb *= Y(roots[j], q**d[j], x * qi * q**sft)
        allmine = [w] + others
        termM = Y(allmine, qi, x)
        termMA = 1 / Y(allmine, qi, x * qi**2) * nb
        # residues at x = w/q_i :  g1 * Res(termM) + g2 * Res(termMA) = 0  ->  g1/g2 = - Res(termMA)/Res(termM)
        r1 = sp.cancel(termM * (x - w / qi)).subs(x, w / qi)
        r2 = sp.cancel(termMA * (x - w / qi)).subs(x, w / qi)
        derived = sp.cancel(-r2 / r1)
        same = sp.prod([(w - ws / qi**2) / (w - ws * qi**2) for ws in others])
        printed, corrected = same, same
        for l in roots:
            if C[l][i] == 0:
                continue
            for y in roots[l]:
                printed *= (w - y * q**(-C[l][i])) / (w - y * q**C[l][i])
                Bli = d[l] * C[l][i]
                corrected *= (w - y * q**(-Bli)) / (w - y * q**Bli)
        syms = set([w] + others + [y for l in roots for y in roots[l]])
        free = lambda e: not (sp.factor(sp.cancel(e)).free_symbols & syms)
        pr = free(derived / printed) or free(derived * printed)
        co = free(derived / corrected) or free(derived * corrected)
        long_nb = any(C[l][i] != 0 and d[l] * C[l][i] != C[l][i] for l in roots)
        bad += (not pr)
        print("  %-3s  %d   | %-5s | %-5s" % (name, i + 1, pr, co))
        ok = ok and co and (pr == (not long_nb))
print("nodes where the printed Frenkel-Reshetikhin equation differs by a function of the roots:", bad)
print("printed form fails exactly at nodes with a long neighbour, B_li form holds at every node:", ok)
sys.exit(0 if ok else 1)
