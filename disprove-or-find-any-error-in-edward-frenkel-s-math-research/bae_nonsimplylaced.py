#!/usr/bin/env python3
"""Independent re-derivation of the general Bethe equations (5.23) of Frenkel-Hernandez,
arXiv:1308.3444v4, for every simple Lie algebra of rank <= 4 and G2.

The paper says (Section 5.6) that (5.23) is the vanishing of the sum of the residues of the
terms of the eigenvalue belonging to M and M A_{i,a q_i}^{-1} at the roots of Q_i(z a q_i).
Everything is taken from the paper:
  * C_{ij} = 2(alpha_i,alpha_j)/(alpha_i,alpha_i), B = DC symmetric, q_i = q^{d_i}      (Section 2.1)
  * A_{i,a} = Y_{i,a q_i^-1} Y_{i,a q_i} * prod_{C_ji=-1} Y_{j,a}^-1
              * prod_{C_ji=-2} Y_{j,a/q}^-1 Y_{j,a q}^-1 * prod_{C_ji=-3} Y_{j,a/q^2}^-1 Y_{j,a}^-1 Y_{j,a q^2}^-1
  * (5.20): Y_{l,c} -> K_l * F_l(cz) * Q_l(c z /q_l) / Q_l(c z q_l), K_l constant, F_l regular at the roots
  * Q_l(z) = prod_s (y_{l,s} - z)                                                           (Section 5.6)

Take M = Y_{i,a} (highest monomial of L(Y_{i,a}); M A_{i,a q_i}^{-1} is the next term of its q-character
for every type).  With x = a z q_i the pole is at x = w (a root of Q_i).  The condition
     Res_{x=w} ( [M] + [M A_{i,a q_i}^-1] ) = 0
is solved for the root-independent data, giving   G_i(w) = RHS_derived(w; roots)   where G_i collects K's and
F's (the left side of (5.23), free of the roots).  RHS_derived is compared with
     RHS_printed   = prod_{s} q_i^2 (w - w_s q_i^-2)/(w - w_s q_i^2) * prod_{l,s} q^{C_li}   (w - y q^{-C_li})  /(w - y q^{C_li})
     RHS_corrected = same-node factor                                * prod_{l,s} q^{B_li}   (w - y q^{-B_li})  /(w - y q^{B_li})
A ratio that still depends on the roots cannot be absorbed in v_i, a_i, u_i or P_{j,i}: the printed equation
then has different solutions.  Finally an exact numerical witness in type B2."""
import sys
import sympy as sp

q = sp.symbols("q", positive=True)
TYPES = {
    "A2": ([[2, -1], [-1, 2]], [1, 1]),
    "A3": ([[2, -1, 0], [-1, 2, -1], [0, -1, 2]], [1, 1, 1]),
    "D4": ([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]], [1, 1, 1, 1]),
    # C_ij = 2(a_i,a_j)/(a_i,a_i); d_i = (a_i,a_i)/2 scaled so that short roots have d = 1
    "B2": ([[2, -1], [-2, 2]], [2, 1]),                      # node 1 long, node 2 short
    "B3": ([[2, -1, 0], [-1, 2, -1], [0, -2, 2]], [2, 2, 1]),
    "C3": ([[2, -1, 0], [-1, 2, -2], [0, -1, 2]], [1, 1, 2]),
    "B4": ([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -2, 2]], [2, 2, 2, 1]),
    "C4": ([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -2], [0, 0, -1, 2]], [1, 1, 1, 2]),
    "F4": ([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]], [2, 2, 1, 1]),
    "G2": ([[2, -1], [-3, 2]], [3, 1]),                      # node 1 long, node 2 short
}


def analyse(name, nroots=2):
    C, d = TYPES[name]
    n = len(d)
    for i in range(n):
        for j in range(n):
            assert d[i] * C[i][j] == d[j] * C[j][i], "B = DC must be symmetric"
    out = []
    w = sp.symbols("w")
    for i in range(n):
        qi = q**d[i]
        others = [sp.symbols("w_%d" % s) for s in range(1, nroots)]           # the other roots of Q_i
        roots = {l: [sp.symbols("y%d_%d" % (l + 1, s)) for s in range(nroots)] for l in range(n) if l != i}
        Qi = lambda x: (w - x) * sp.prod([(ws - x) for ws in others])
        Q = lambda l, x: sp.prod([(y - x) for y in roots[l]])
        # x = a z q_i.  [M] = K_i F_i Q_i(x/q_i^2)/Q_i(x);  A_{i,a q_i}^{-1} under (5.20):
        #   Y_{i,a}^-1 Y_{i,a q_i^2}^-1 -> (K_i^2 F F)^-1 Q_i(x)/Q_i(x/q_i^2) * Q_i(x q_i^2)/Q_i(x)
        #   neighbours j with C_ji = -1: Y_{j,a q_i} -> Q_j(x/q_j)/Q_j(x q_j); C_ji=-2: Y_{j,a q_i/q} Y_{j,a q_i q}; C_ji=-3: shifts q^-2,1,q^2
        nb = sp.Integer(1)
        for j in range(n):
            if j == i or C[j][i] == 0:
                continue
            qj = q**d[j]
            shifts = {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[C[j][i]]
            for sft in shifts:
                nb *= Q(j, w * q**sft / qj) / Q(j, w * q**sft * qj)
        # residues at x = w:  G * Q_i(w/q_i^2) + Q_i(w q_i^2) * nb = 0  (G collects the root-free data)  =>
        derived = -Qi(w * qi**2) * nb / Qi(w / qi**2)
        # the simple zero of Q_i at x = w cancels between numerator conventions; remove the s = k factor:
        derived = sp.cancel(derived / (-(w - w * qi**2) / (w - w / qi**2)))
        same = sp.prod([qi**2 * (w - ws / qi**2) / (w - ws * qi**2) for ws in others])
        printed, corrected = same, same
        for l in roots:
            if C[l][i] == 0:
                continue
            for y in roots[l]:
                printed *= q**C[l][i] * (w - y * q**(-C[l][i])) / (w - y * q**C[l][i])
                Bli = d[l] * C[l][i]
                corrected *= q**Bli * (w - y * q**(-Bli)) / (w - y * q**Bli)
        rp = sp.factor(sp.cancel(derived / printed)); rc = sp.factor(sp.cancel(derived / corrected))
        allroots = set([w] + others + [y for l in roots for y in roots[l]])
        long_nb = [l + 1 for l in roots if C[l][i] != 0 and d[l] * C[l][i] != C[l][i]]
        out.append((i + 1, not (rp.free_symbols & allroots), not (rc.free_symbols & allroots), long_nb, rp))
    return out


if __name__ == "__main__":
    ok = True
    print("type node | printed (5.23) = residue condition up to a constant | with q^{B_li} | neighbours l with B_li != C_li")
    for name in TYPES:
        for (i, pr, co, lnb, rp) in analyse(name):
            print("  %-3s  %d   | %-5s | %-5s | %s" % (name, i, pr, co, lnb))
            ok = ok and co and (pr == (not lnb))
            if name == "B2" and not pr:
                print("       B2 node %d: residue condition / printed right side =" % i, rp)

    # ---- exact witness, type B2, node i = 2 (short), neighbour l = 1 (long): C_12 = -1, B_12 = -2 ------------
    # one root w of Q_2, one root y of Q_1; eigenvalue terms of M = Y_{2,a}, M A_{2,aq}^{-1} with constants K_2 = g, K_1 = 1, F = 1:
    #   t(x) = g (w - x/q^2)/(w - x)  +  g^-1 (w - x q^2)/(w - x) * (y - x/q^2)/(y - x q^2)        (x = a z q, q_1 = q^2)
    x, g = sp.symbols("x g")
    Q0 = sp.Integer(2); w0 = sp.Integer(1)
    def residue(y0, g2):          # residue at x = w0, as a function of G = g^2
        t = (w0 - x / Q0**2) + (1 / g2) * (w0 - x * Q0**2) * (y0 - x / Q0**2) / (y0 - x * Q0**2)
        return sp.nsimplify(t.subs(x, w0))
    pr = lambda y0: Q0**-1 * (w0 - y0 * Q0) / (w0 - y0 / Q0)        # printed cross factor, C_12 = -1
    co = lambda y0: Q0**-2 * (w0 - y0 * Q0**2) / (w0 - y0 / Q0**2)  # corrected, B_12 = -2
    y1, y2 = sp.Integer(3), sp.Integer(5)
    G1 = sp.solve(residue(y1, g), g)[0]                               # twist data that cancels the pole when y = 3
    # both forms claim  G = const * factor(y); calibrate const at y1, predict G at y2, test the true residue there
    Gp = G1 * pr(y2) / pr(y1); Gc = G1 * co(y2) / co(y1)
    rp_, rc_ = residue(y2, Gp), residue(y2, Gc)
    print("B2 witness q=2, w=1: pole cancelled at y=3 with G =", G1)
    print("   move the neighbour root to y=5:  residue with G predicted by printed (5.23):", rp_, "; by the q^{B_li} form:", rc_)
    ok = ok and rp_ != 0 and rc_ == 0
    print("printed (5.23) fails exactly for long neighbours, and the q^{B_li} form always holds:", ok)
    sys.exit(0 if ok else 1)
