#!/usr/bin/env python3
"""Example 4.9 (ii), (iii) of arXiv:1308.3444v4: derive the Baxter relation from the
printed q-character by the substitution of Theorem 4.8,
    Y_{i, q^e}  ->  [omega_i] [L_{i, q^{e-d_i}}] / [L_{i, q^{e+d_i}}],
and compare term by term with the printed relation.  Pure bookkeeping, no deps.
A term is (weight vector, sorted tuple of (node, exponent) for the L factors)."""
from collections import Counter


def relation(qchar, d):
    terms = []
    for mono in qchar:                       # mono: list of (node, exponent, power)
        wt, num, den = Counter(), Counter(), Counter()
        for (i, e, p) in mono:
            wt[i] += p
            (num if p > 0 else den)[(i, e - d[i])] += 1
            (den if p > 0 else num)[(i, e + d[i])] += 1
        terms.append((wt, num, den))
    common = Counter()
    for _, _, den in terms:
        common |= den
    out = []
    for wt, num, den in terms:
        fac = num + (common - den)
        fac = fac - (fac & Counter()) 
        # cancel anything common to numerator and remaining denominator (none here)
        out.append((tuple(sorted((i, w) for i, w in wt.items() if w)), tuple(sorted(fac.elements()))))
    return tuple(sorted(common.elements())), out


def show(name, qchar, d, printed_lhs, printed):
    lhs, derived = relation(qchar, d)
    ok = lhs == tuple(sorted(printed_lhs))
    print(name, "| left side factors match:", ok)
    for k, (dv, pr) in enumerate(zip(derived, printed)):
        pr = (tuple(sorted(pr[0])), tuple(sorted(pr[1])))
        good = dv == pr
        ok = ok and good
        print("   term %d: %s" % (k + 1, "matches" if good else "DIFFERS  derived weight %s, printed weight %s; L-factors equal: %s"
                                  % (dict(dv[0]), dict(pr[0]), dv[1] == pr[1])))
    return ok


# (ii) sl3: chi_q(L(Y_{1,1})) = Y_{1,1} + Y_{1,q^2}^-1 Y_{2,q} + Y_{2,q^3}^-1
sl3 = [[(1, 0, 1)], [(1, 2, -1), (2, 1, 1)], [(2, 3, -1)]]
sl3_printed = [([(1, 1)], [(1, -1), (2, 2)]),
               ([(2, 1), (1, -1)], [(1, 3), (2, 0)]),
               ([(1, -1)], [(1, 1), (2, 4)])]            # printed: [L_{1,q}][L_{2,q^4}][-omega_1]
ok2 = show("Example 4.9(ii) sl3", sl3, {1: 1, 2: 1}, [(1, 1), (2, 2)], sl3_printed)

# (iii) B2 (q_1 = q^2, q_2 = q): chi_q(L(Y_{2,1})) = Y_{2,1} + Y_{2,q^2}^-1 Y_{1,q} + Y_{1,q^5}^-1 Y_{2,q^4} + Y_{2,q^6}^-1
b2 = [[(2, 0, 1)], [(2, 2, -1), (1, 1, 1)], [(1, 5, -1), (2, 4, 1)], [(2, 6, -1)]]
b2_printed = [([(2, 1)], [(2, -1), (1, 3), (2, 5)]),
              ([(1, 1), (2, -1)], [(2, 3), (1, -1), (2, 5)]),
              ([(2, 1), (1, -1)], [(2, 3), (1, 7), (2, 1)]),
              ([(2, -1)], [(2, 7), (2, 1), (1, 3)])]
ok3 = show("Example 4.9(iii) B2", b2, {1: 2, 2: 1}, [(2, 1), (1, 3), (2, 5)], b2_printed)
print("sl3 relation as printed is what Theorem 4.8 gives:", ok2, "| B2:", ok3)
