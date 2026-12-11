#!/usr/bin/env python3
"""sl3 check of the generalized Bethe Ansatz equations (5.23) [bae gen] of
arXiv:1308.3444v4 against Theorem 5.11, and of which form of the constant a_i
in (5.22) makes them agree.

Setting: W with highest monomial Y_{1,b1}^{n1} Y_{2,b2}^{n2} (so P_1 = (1-z b1)^{n1},
P_2 = (1-z b2)^{n2}), weight omega - m1 alpha_1 - m2 alpha_2, node i = 1.
Theorem 5.11 sends Y_{l,c} -> q^{m_l} a_l u_l F_l(cz/q)/F_l(czq), F_l = f_l Q_l.
The monomials M (containing Y_{1,1}) and M A_{1,q}^{-1}, A_{1,q} = Y_{1,1} Y_{1,q^2} Y_{2,q}^{-1},
share the pole at Q_1(zq) = 0; the residues cancel at z = w/q iff

  F_1(w/q^2)/F_1(w q^2) = - (c_1^-2 c_2) F_2(w/q)/F_2(wq),   c_l = q^{m_l} a_l u_l.

The f-ratios are rational because of sum_l C_{il}(x) Ctilde_{lj}(x) = delta_ij
(checked below), giving  prod_b ((1 - wq/b)/(1 - w/(qb)))^{u_{1,b}}.
"""
import sympy as sp

q, v1, b1, b2, x = sp.symbols("q v1 b1 b2 x")

# quantum Cartan identity used for the f-ratio (x = q^r)
Cx = sp.Matrix([[x + 1 / x, -1], [-1, x + 1 / x]])
Ct = Cx.inv()
ident = sp.simplify((Ct[0, 0] * (x**-2 - x**2) + Ct[1, 0] * (x - 1 / x)) + (x - 1 / x)) == 0 and \
        sp.simplify(Ct[0, 1] * (x**-2 - x**2) + Ct[1, 1] * (x - 1 / x)) == 0
print("Cartan identity for the f-ratio:", ident)

Cinv = sp.Matrix([[2, -1], [-1, 2]]).inv()


def check(n1, n2, m1, m2, variant):
    ws = sp.symbols("w1:%d" % (m1 + 1))
    xs = sp.symbols("y1:%d" % (m2 + 1)) if m2 else ()
    w = ws[0]
    Q1 = lambda t: sp.prod([(s - t) for s in ws])
    Q2 = lambda t: sp.prod([(s - t) for s in xs])
    lam = (n1, n2)                                   # omega(alpha_j^vee)
    # exponent of q in a_l, both readings of (5.22)
    aexp = [sum(-Cinv[j, l] * (lam[l] if variant == "printed" else lam[j]) for j in range(2)) for l in range(2)]
    # c_1^-2 c_2 = q^{-2 m1 + m2} a_1^-2 a_2 u_1^-2 u_2 ,  u_1^2 u_2^-1 = v_1
    const = q**(-2 * m1 + m2) * q**(-2 * aexp[0] + aexp[1]) / v1
    fratio = ((1 - w * q / b1) / (1 - w / (q * b1)))**n1          # f_1(w/q^2) f_2(wq) / (f_1(wq^2) f_2(w/q))
    residue = fratio * Q1(w / q**2) / Q1(w * q**2) + const * Q2(w / q) / Q2(w * q)
    # (5.23) for i = 1, k = 1
    P1 = lambda t: (1 - t * b1)**n1
    lhs = v1 * q**n1 * P1(1 / (q * w)) / P1(q / w)
    rhs = sp.prod([q**2 * (w - s / q**2) / (w - s * q**2) for s in ws[1:]]) * \
          sp.prod([(w - s * q) / (q * (w - s / q)) for s in xs])
    # residue = 0  <=>  lhs = rhs  means residue/(lhs - rhs) has no zeros/poles on the solution set;
    # test the exact identity  residue * (something nonvanishing) == (lhs - rhs): compare ratios
    r1 = sp.cancel(-fratio * Q1(w / q**2) / Q1(w * q**2) / (const * Q2(w / q) / Q2(w * q)))   # = 1 on solutions
    r2 = sp.cancel(lhs / rhs)                                                                  # = 1 on solutions
    return sp.cancel(r1 - r2) == 0 or sp.cancel(r1 * r2 - 1) == 0


for variant in ("printed", "alpha_j"):
    res = [check(n1, n2, m1, m2, variant) for (n1, n2, m1, m2) in
           [(1, 0, 1, 0), (1, 1, 1, 1), (2, 1, 2, 1), (1, 2, 2, 2), (0, 1, 1, 1)]]
    print("a_i as %-8s: residue condition of Theorem 5.11 is exactly (5.23) in all 5 cases: %s  %s" % (variant, all(res), res))
