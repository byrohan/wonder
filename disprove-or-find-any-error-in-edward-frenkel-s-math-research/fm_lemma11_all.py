#!/usr/bin/env python3
"""Frenkel-Mukhin, math/9911112v3, proof of Lemma 1.1 (TeX lines 411-420): the listed 'minimal' denominators d(q)
of C(q)^-1, C(q)_ij = (q_i + 1/q_i) delta_ij + (1 - delta_ij) [C_ij]_q, for A, B, C, D, F4, G2 in small rank.
For each: does the printed d(q) clear C(q)^-1 to Laurent polynomials, and is it minimal (equal, up to a unit, to
the least common denominator)?  E-types are not covered here."""
import sys
import sympy as sp

q = sp.symbols("q")
qn = lambda n: sum(q**k for k in range(-(abs(n) - 1), abs(n), 2)) * (1 if n >= 0 else -1)


def cartan(typ, l):
    C = sp.zeros(l)
    for i in range(l):
        C[i, i] = 2
    edges = [(i, i + 1) for i in range(l - 1)]
    if typ == "D":
        edges = [(i, i + 1) for i in range(l - 2)] + [(l - 3, l - 1)]
    for i, j in edges:
        C[i, j] = C[j, i] = -1
    d = [1] * l
    if typ == "B": C[l - 1, l - 2] = -2; d = [2] * (l - 1) + [1]          # C_ij = 2(a_i,a_j)/(a_i,a_i); node l short
    if typ == "C": C[l - 2, l - 1] = -2; d = [1] * (l - 1) + [2]          # node l long
    if typ == "F": C[2, 1] = -2; d = [2, 2, 1, 1]
    if typ == "G": C[1, 0] = -3; d = [3, 1]                               # node 1 long
    return C, d


def printed(typ, l):
    return {"A": sum(q**k for k in range(-l, l + 1, 2)),
            "B": sum(q**k for k in range(-(2 * l - 1), 2 * l, 2)),          # symmetric reading of the printed sum
            "C": q**(l + 1) + q**(-l - 1),
            "D": (q + 1 / q) * (q**(l - 1) + q**(1 - l)),
            "F": q**9 + q**-9, "G": q**6 + q**-6}[typ]


def main():
    ok_all = True
    for typ, ranks in (("A", range(1, 7)), ("B", range(2, 6)), ("C", range(2, 6)), ("D", range(4, 7)), ("F", [4]), ("G", [2])):
        for l in ranks:
            C, d = cartan(typ, l)
            Cq = sp.Matrix(l, l, lambda i, j: q**d[i] + q**-d[i] if i == j else qn(C[i, j]))
            inv = Cq.inv()
            dens = [sp.Poly(sp.fraction(sp.cancel(inv[i, j]))[1], q) for i in range(l) for j in range(l)]
            lcd = dens[0]
            for p in dens[1:]:
                lcd = sp.lcm(lcd, p)
            strip = lambda p: sp.Poly(sp.factor_list(p.as_expr())[1] and sp.Mul(*[f**e for f, e in sp.factor_list(p.as_expr())[1] if f != q]) or 1, q)
            lcd = strip(lcd)
            pr = strip(sp.Poly(sp.numer(sp.together(printed(typ, l))), q))
            clears = sp.rem(pr, lcd).is_zero
            minimal = clears and pr.degree() == lcd.degree()
            print("%s_%d: printed d(q) clears C(q)^-1: %s ; and is minimal: %s" % (typ, l, clears, minimal))
            ok_all = ok_all and (clears == (typ != "B"))
    print("only the B_l line fails:", ok_all)
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
