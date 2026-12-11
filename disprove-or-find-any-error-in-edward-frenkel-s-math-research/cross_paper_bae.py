#!/usr/bin/env python3
"""Two Frenkel-Hernandez papers against each other.

Paper A: arXiv:1308.3444v4, eq. (5.23)  [(5.8) in the journal numbering used by paper B]:
    neighbour factor  q^{C_li} (w - y q^{-C_li}) / (w - y q^{C_li}).
Paper B: arXiv:1606.05301v3 (Spectra of quantum KdV Hamiltonians, Langlands duality, and affine opers), Section 5:
    QQ~-system   v_i Q_i(u/q_i) Q~_i(u q_i) - v_i^-1 Q_i(u q_i) Q~_i(u/q_i)
                   = prod_{C_ij=-1} Q_j(u) prod_{C_ij=-2} Q_j(u/q) Q_j(uq) prod_{C_ij=-3} Q_j(u/q^2) Q_j(u) Q_j(u q^2)
    and from it   (BAE)  v_i^-2 prod_j Q_j(w q^{B_ij}) / Q_j(w q^{-B_ij}) = -1,   B = DC symmetric,
    followed by the sentence that (BAE) "is equivalent to formula (5.8) of [FH] (note that an overall minus sign
    is missing in that formula)".

Checked here, symbolically, for A2, A3, D4, B2, B3, C3, B4, C4, F4, G2:
  (1) paper B's (BAE) does follow from paper B's QQ~-system (so B is internally consistent);
  (2) paper B's (BAE) agrees, up to a factor free of the roots, with the residue condition derived from
      paper A's own A_{i,a} and (5.20) (bae_nonsimplylaced.py);
  (3) paper B's (BAE) agrees with paper A's printed (5.23) up to a root-free factor only when no neighbour is long.
So the equivalence asserted in paper B is false as the formulas are printed, for every non-simply-laced type, and
the discrepancy is not the overall sign that paper B mentions."""
import sys
import sympy as sp
from bae_nonsimplylaced import TYPES, q

ok = True
w = sp.symbols("w")
print("type node | (1) BAE_B from QQ~ | (3) BAE_B = printed (5.23)_A up to constant | BAE_B = B_li form")
for name, (C, d) in TYPES.items():
    n = len(d)
    for i in range(n):
        qi = q**d[i]
        roots = {j: [sp.symbols("y%d_%d" % (j + 1, s)) for s in range(2)] for j in range(n)}
        roots[i][0] = w
        Q = lambda j, x: sp.prod([(y - x) for y in roots[j]])
        # (1): right side of the QQ~-system at u = w q_i and u = w / q_i; at a root w of Q_i the left side reduces to
        #      -v^-1 Q_i(w q_i^2) Q~_i(w)  and  v Q_i(w/q_i^2) Q~_i(w), so  -v^-2 Q_i(w q_i^2)/Q_i(w/q_i^2) = RHS(w q_i)/RHS(w/q_i)
        def rhs(u):
            out = sp.Integer(1)
            for j in range(n):
                if j == i or C[i][j] == 0:
                    continue
                for sft in {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[C[i][j]]:
                    out *= Q(j, u * q**sft)
            return out
        v = sp.symbols("v")
        # BAE_B without the j = i factor's vanishing root: write F_B = prod_{j != i} Q_j(w q^{B_ij})/Q_j(w q^{-B_ij})
        FB = sp.Integer(1)
        for j in range(n):
            if j != i and C[i][j] != 0:
                Bij = d[i] * C[i][j]
                FB *= Q(j, w * q**Bij) / Q(j, w * q**(-Bij))
        # from the QQ~-system: rhs(w q_i)/rhs(w/q_i) must equal 1/FB   (then -v^-2 Qi(wq_i^2)/Qi(w/q_i^2) * FB = ... = -1 form)
        c1 = sp.cancel(rhs(w * qi) / rhs(w / qi) * FB) == 1
        # paper A printed and corrected neighbour factors, as functions of the roots
        printed = sp.Integer(1); corrected = sp.Integer(1)
        for l in range(n):
            if l == i or C[l][i] == 0:
                continue
            for y in roots[l]:
                printed *= q**C[l][i] * (w - y * q**(-C[l][i])) / (w - y * q**C[l][i])
                Bli = d[l] * C[l][i]
                corrected *= q**Bli * (w - y * q**(-Bli)) / (w - y * q**Bli)
        syms = set(y for l in range(n) for y in roots[l])
        free = lambda e: not (sp.factor(sp.cancel(e)).free_symbols & syms)
        # the two papers may put the factor on opposite sides: accept either FB or 1/FB
        c3 = free(FB / printed) or free(FB * printed)
        c2 = free(FB / corrected) or free(FB * corrected)
        long_nb = any(C[l][i] != 0 and l != i and d[l] * C[l][i] != C[l][i] for l in range(n))
        print("  %-3s  %d   | %-5s | %-5s | %-5s" % (name, i + 1, c1, c3, c2))
        ok = ok and c1 and c2 and (c3 == (not long_nb))
print("paper B's BAE = B_li form everywhere, and differs from paper A's printed (5.23) exactly at nodes with a long neighbour:", ok)
sys.exit(0 if ok else 1)
