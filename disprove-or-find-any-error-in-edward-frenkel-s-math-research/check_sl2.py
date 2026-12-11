#!/usr/bin/env python3
"""Exact rank-one (sl2) audit of displayed formulas in

    E. Frenkel, D. Hernandez, "Baxter's relations and spectra of quantum
    integrable models", arXiv:1308.3444v4.

Everything is checked symbolically over Q(q, a, v) with sympy; nothing is
numerical.  Each check prints PASS / FAIL and the script ends with a summary.
Labels in brackets are the \\label{} names in the arXiv v4 TeX source.

The commutation relation used throughout is the paper's own (its equation
(6.28) [drinfeldun] and the sl2 remark in Section 5.8):

    [x^+_{1,r}, x^-_{1,s}] = (phi^+_{1,r+s} - phi^-_{1,r+s}) / (q - q^{-1}),

with phi^+(z) = sum_{m>=0} phi^+_m z^m, phi^-(z) = sum_{m>=0} phi^-_{-m} z^{-m},
phi^+_0 = k, phi^-_0 = k^{-1}.
"""
import sys
import sympy as sp

q, a, z, v, w = sp.symbols("q a z v w")
D = q - 1 / q
RESULTS = []


def qn(n):
    return sp.cancel((q**n - q**(-n)) / D)


def qfact(n):
    r = sp.Integer(1)
    for i in range(1, n + 1):
        r *= qn(i)
    return sp.cancel(r)


def qbin(m, r):
    if r < 0 or r > m:
        return sp.Integer(0)
    return sp.cancel(qfact(m) / (qfact(r) * qfact(m - r)))


def is_zero(e):
    return sp.cancel(sp.together(e)) == 0


def report(name, ok, detail=""):
    RESULTS.append((name, ok))
    print(("PASS  " if ok else "FAIL  ") + name + (("\n        " + detail) if detail else ""))


def coeff_plus(expr, n):
    """coefficient of z^n (n >= 0) in the expansion of expr at z = 0"""
    if n < 0:
        return sp.Integer(0)
    return sp.cancel(sp.diff(expr, z, n).subs(z, 0) / sp.factorial(n))


def coeff_minus(expr, n):
    """coefficient of z^n (n <= 0) in the expansion of expr at z = infinity"""
    if n > 0:
        return sp.Integer(0)
    e = sp.cancel(expr.subs(z, 1 / w))
    return sp.cancel(sp.diff(e, w, -n).subs(w, 0) / sp.factorial(-n))


# ---------------------------------------------------------------------------
# 1. Example 3.12 [exkr]: KR module W_{k, a q^{1-2k}}, basis w_0..w_k
# ---------------------------------------------------------------------------
def kr_xp(k, r, A=a):
    M = sp.zeros(k + 1, k + 1)
    for j in range(1, k + 1):
        M[j - 1, j] = A**r * q**(2 * r * (-j + 1))
    return M


def kr_xm(k, r, A=a):
    M = sp.zeros(k + 1, k + 1)
    for j in range(0, k):
        M[j + 1, j] = A**r * q**(-2 * r * j) * qn(j + 1) * qn(k - j)
    return M


def kr_phi(k, j, A=a):
    return q**(k - 2 * j) * (1 - q**(-2 * k) * z * A) * (1 - q**2 * z * A) / (
        (1 - q**(-2 * j + 2) * z * A) * (1 - q**(-2 * j) * z * A))


def check_kr():
    ok = True
    for k in range(1, 4):
        for r in range(-2, 3):
            for s in range(-2, 3):
                C = kr_xp(k, r) * kr_xm(k, s) - kr_xm(k, s) * kr_xp(k, r)
                n = r + s
                for j in range(k + 1):
                    ph = kr_phi(k, j)
                    rhs = (coeff_plus(ph, n) - coeff_minus(ph, n)) / D
                    if not is_zero(C[j, j] - rhs):
                        ok = False
                for i in range(k + 1):
                    for j in range(k + 1):
                        if i != j and not is_zero(C[i, j]):
                            ok = False
    report("[exkr] Example 3.12: stated KR action satisfies [x+_r,x-_s]=(phi+ - phi-)/(q-1/q), k<=3, |r|,|s|<=2", ok)


def Y(e):
    """Y_{1, a q^e} evaluated on phi(z):  q (1 - a q^{e-1} z)/(1 - a q^{e+1} z)"""
    return q * (1 - a * q**(e - 1) * z) / (1 - a * q**(e + 1) * z)


def Ainv(e):
    """A_{1, a q^e}^{-1} = (Y_{a q^{e-1}} Y_{a q^{e+1}})^{-1}"""
    return 1 / (Y(e - 1) * Y(e + 1))


def kr_monomials(k):
    """q-character of L(Y_b Y_{bq^2} ... Y_{bq^{2(k-1)}}), b = a q^{1-2k}, from the
    Frenkel-Reshetikhin sl2 formula (independent of Example 3.12).  Each monomial
    is a dict {exponent e of q in the spectral parameter a q^e : power of Y}."""
    b = 1 - 2 * k
    out = []
    for j in range(k + 1):          # j = number of lowered factors
        m = {}
        for i in range(0, k - j):
            m[b + 2 * i] = m.get(b + 2 * i, 0) + 1
        for i in range(k - j, k):
            m[b + 2 * i + 2] = m.get(b + 2 * i + 2, 0) - 1
        out.append({e: p for e, p in m.items() if p})
    return out


def mono_mul(m1, m2):
    m = dict(m1)
    for e, p in m2.items():
        m[e] = m.get(e, 0) + p
    return {e: p for e, p in m.items() if p}


def A_inv_mono(e):
    return {e - 1: -1, e + 1: -1}


def check_exkr_vs_recu():
    ok_ex, ok_lw, ok_recu = True, True, True
    for k in range(1, 6):
        mons = kr_monomials(k)
        top = mons[0]
        # Example 3.12: top * (1 + A_a^-1 + A_a^-1 A_{aq^-2}^-1 + ... )
        cur = dict(top)
        ex = [dict(cur)]
        for s in range(k):
            cur = mono_mul(cur, A_inv_mono(-2 * s))
            ex.append(dict(cur))
        if ex != mons:
            ok_ex = False
        # l-weights of the explicit module agree with the monomials
        if k <= 3:
            for j in range(k + 1):
                val = sp.Integer(1)
                for e, p in mons[j].items():
                    val *= Y(e) ** p
                if not is_zero(val - kr_phi(k, j)):
                    ok_lw = False
        # (4.15) [recu]: chi~(W_k) - chi~(W_{k-1}) is the single monomial
        # (A_a A_{aq^-2} ... A_{a q^{2-2k}})^{-1}
        if k >= 2:
            norm_k = [mono_mul(m, {e: -p for e, p in top.items()}) for m in mons]
            mk1 = kr_monomials_shift(k - 1, 3 - 2 * k)
            top1 = mk1[0]
            norm_k1 = [mono_mul(m, {e: -p for e, p in top1.items()}) for m in mk1]
            extra = [m for m in norm_k if m not in norm_k1]
            endpoint = {}
            for s in range(k):
                endpoint = mono_mul(endpoint, A_inv_mono(-2 * s))   # last s = k-1: a q^{2-2k}
            if not (all(m in norm_k for m in norm_k1) and extra == [endpoint]):
                ok_recu = False
    report("[exkr] Example 3.12 q-character = Frenkel-Reshetikhin formula for W_{k,aq^{1-2k}}, k<=5", ok_ex)
    report("[exkr] l-weights of the explicit basis w_j = those monomials (Y -> q(1-a z/q)/(1-a q z)), k<=3", ok_lw)
    report("(4.15) [recu] vs Example 3.12: chi~(W_k)-chi~(W_{k-1}) = (A_a ... A_{a q^{2-2k}})^{-1}, endpoint a q^{2-2k}, k<=5", ok_recu)


def kr_monomials_shift(k, bexp):
    """same as kr_monomials but for W_{k, a q^{bexp}}"""
    out = []
    for j in range(k + 1):
        m = {}
        for i in range(0, k - j):
            m[bexp + 2 * i] = m.get(bexp + 2 * i, 0) + 1
        for i in range(k - j, k):
            m[bexp + 2 * i + 2] = m.get(bexp + 2 * i + 2, 0) - 1
        out.append({e: p for e, p in m.items() if p})
    return out


# ---------------------------------------------------------------------------
# 2. Prefundamental examples: L^+ (Example 3.5), R^+ (Example 3.15), Lbar^+ (Example 3.16)
# ---------------------------------------------------------------------------
J = 7  # truncation; relations are tested on v_0..v_{J-2}


def check_Lplus():
    xp0 = sp.zeros(J, J)
    xm1 = sp.zeros(J, J)
    for j in range(1, J):
        xp0[j - 1, j] = 1
    for j in range(0, J - 1):
        xm1[j + 1, j] = -a * q**(-j) * qn(j + 1) / D
    C = xp0 * xm1 - xm1 * xp0
    ok = all(is_zero(C[j, j] - coeff_plus(q**(-2 * j) * (1 - z * a), 1) / D) for j in range(J - 1))
    report("Example 3.5 L^+_{1,a}: [x+_0,x-_1] v_j = phi+_1 v_j/(q-1/q), j<=5", ok)


def check_Rplus():
    def comm(sign):
        xp0 = sp.zeros(J, J)
        xm1 = sp.zeros(J, J)
        for j in range(0, J - 1):
            xp0[j + 1, j] = q**(2 * j)
        for j in range(1, J):
            xm1[j - 1, j] = sign * a * q**(1 - j) * qn(j) / D
        return xp0 * xm1 - xm1 * xp0
    C = comm(-1)                    # as printed
    rhs = [coeff_plus(q**(2 * j) * (1 - z * a), 1) / D for j in range(J - 1)]
    ok_printed = all(is_zero(C[j, j] - rhs[j]) for j in range(J - 1))
    ratios = {sp.cancel(C[j, j] / rhs[j]) for j in range(J - 1)}
    report("Example 3.15 R^+_{1,a} AS PRINTED: [x+_0,x-_1] v*_j = phi+_1 v*_j/(q-1/q), j<=5", ok_printed,
           "LHS/RHS on every v*_j = %s ; at j=0: LHS = %s, RHS = %s" % (ratios, sp.cancel(C[0, 0]), sp.cancel(rhs[0])))
    C2 = comm(+1)
    ok_fixed = all(is_zero(C2[j, j] - rhs[j]) for j in range(J - 1))
    report("Example 3.15 R^+_{1,a} with the sign of x-_{1,1} flipped: same relation, j<=5", ok_fixed)
    return ok_printed, ok_fixed


def check_Lbarplus():
    # x^-_{1,0} v*_j = -q^{2j} v*_{j+1};  x^+_{1,-1} v*_j = a^{-1} q^{1-j}[j]/(q-1/q) v*_{j-1}
    # phi^-(z) v*_j = q^{2j}(1-(za)^{-1}) v*_j ; paper's (6.28) [drinfeldun] with m=1:
    #   [x^+_{1,-1}, x^-_{1,0}] = - phi^-_{1,-1}/(q-1/q)
    xm0 = sp.zeros(J, J)
    xpm1 = sp.zeros(J, J)
    for j in range(0, J - 1):
        xm0[j + 1, j] = -q**(2 * j)
    for j in range(1, J):
        xpm1[j - 1, j] = a**(-1) * q**(1 - j) * qn(j) / D
    C = xpm1 * xm0 - xm0 * xpm1
    rhs = [-coeff_minus(q**(2 * j) * (1 - 1 / (z * a)), -1) / D for j in range(J - 1)]
    ok = all(is_zero(C[j, j] - rhs[j]) for j in range(J - 1))
    ratios = {sp.cancel(C[j, j] / rhs[j]) for j in range(J - 1)}
    report("Example 3.16 Lbar^+_{1,a} AS PRINTED vs the paper's displayed relation (6.28) [drinfeldun], m=1, j<=5", ok,
           "LHS/RHS on every v*_j = %s" % ratios)
    return ok


# ---------------------------------------------------------------------------
# 3. Section 5.7 [sl2ex] and Examples [expequaun], [exppol1]
# ---------------------------------------------------------------------------
def check_sl2ex_misprint():
    okp, okm = True, True
    for N in range(1, 4):
        k1 = sp.diag(*[q**(N - 2 * j) for j in range(N + 1)])      # phi^+_0 from Example 3.12 (a=1)
        xpm1 = kr_xp(N, -1, A=sp.Integer(1))
        for r in range(0, N + 1):
            for m in range(0, 3):
                for j in range(r, N + 1):
                    vec = sp.zeros(N + 1, 1)
                    vec[j] = 1
                    claimed = q**(r * (N - 2) - m * (N - 2 * j))
                    for sign, flag in ((+1, "p"), (-1, "m")):
                        out = ((xpm1 * k1) ** r) * (k1 ** (sign * m)) * vec
                        good = is_zero(out[j - r] - claimed)
                        if flag == "p" and not good:
                            okp = False
                        if flag == "m" and not good:
                            okm = False
    report("Sec 5.7 [sl2ex] AS PRINTED: (x+_{1,-1}k_1)^r k_1^m w_j = q^{r(N-2)-m(N-2j)} w_{j-r}", okp,
           "e.g. N=1,r=0,m=1,j=0: k_1 w_0 = q w_0 by Example 3.12, but the display gives q^{-1} w_0")
    report("Sec 5.7 [sl2ex] with k_1^m replaced by k_1^{-m} (as in the preceding display): same identity", okm)


def geom(x, r):
    """sum_{m>=r} qbin(m,r) x^m  =  x^r / prod_{i=0}^{r} (1 - x q^{r-2i})"""
    den = sp.Integer(1)
    for i in range(r + 1):
        den *= (1 - x * q**(r - 2 * i))
    return x**r / den


def check_geom():
    ok = True
    x = sp.symbols("x")
    for r in range(0, 4):
        ser = sp.series(geom(x, r), x, 0, r + 5).removeO()
        direct = sum(qbin(m, r) * x**m for m in range(r, r + 5))
        if not is_zero(sp.expand(ser - direct)):
            ok = False
    report("helper: sum_{m>=r} [m choose r]_q x^m = x^r/prod_{i=0}^r(1-x q^{r-2i}) (series to 5 terms, r<=3)", ok)


def Q1(N, j, sgn=1):
    """the displayed eigenvalue Q_1(z,u) of [sl2ex] on w_j, v = u^2.
    sgn=-1 replaces (q-1/q)^r by (-(q-1/q))^r (what the trace gives if the sign
    of x^-_{1,1} on R^+ is flipped and nothing else is changed)."""
    tot = sp.Integer(0)
    for r in range(0, N + 1):
        P = sp.Integer(1)
        for i in range(j - r):
            P *= (1 - z * q**(2 * i))
        if r > j:
            continue
        pref = (sgn * D)**r * qfact(N - j + r) * qbin(j, r) * z**r * P / (
            q**(sp.Rational(r * (r + 1), 2) - r * N) * qfact(N - j))
        tot += pref * geom(v * q**(-(r + N - 2 * j)), r)
    return sp.cancel(sp.together(tot))


def check_exppol1():
    Q = Q1(1, 1)
    printed = ((1 - z) * (1 - v / q) + z * v * D) / ((1 - v * q) * (1 - v / q))
    report("Example 5.16 [exppol1] N=j=1: general formula of [sl2ex] = printed Baxter polynomial", is_zero(Q - printed))
    w1 = (1 - v / q) / (1 - v * q)
    report("Example 5.16 [exppol1] root w_1 = (1-u^2/q)/(1-u^2 q)", is_zero(Q.subs(z, w1)))
    report("Example 5.16 [exppol1] w_1 at u^2=q^2 equals 1/(1+q+q^2)", is_zero(w1.subs(v, q**2) - 1 / (1 + q + q**2)))
    report("Example 5.14 [expequaun] w_1 solves v q (w_1-q^-2)/(w_1-1) = 1", is_zero(v * q * (w1 - q**-2) / (w1 - 1) - 1))


def tq_remainder(N, j, sgn=1):
    """Remainder of  (z - q^{-2N}) Q(z q^{-2}) + v^{-1} q^{-N-2j} (z-1) Q(z q^2)  modulo Q(z),
    i.e. the numerator of the generalized Baxter TQ expression of Example 5.13(i) / Example 5.16 [exppol1]
    with P(z) = prod_{i=1}^N (1 - z q^{1-2i}), deg P = N, ht = j.  Zero remainder <=> no poles
    at the roots of Q <=> Bethe Ansatz equations (5.24) [bae sl2] hold for the roots."""
    Q = sp.numer(sp.together(Q1(N, j, sgn)))
    Qp = sp.Poly(sp.expand(Q), z)
    num = (z - q**(-2 * N)) * Qp.as_expr().subs(z, z / q**2) + q**(-N - 2 * j) / v * (z - 1) * Qp.as_expr().subs(z, z * q**2)
    rem = sp.rem(sp.Poly(sp.expand(sp.cancel(num * v * q**(4 * N + 4 * j))), z), Qp, z)
    return Qp.degree(), sp.cancel(rem.as_expr())


def check_tq():
    ok_deg, ok_rem, flipped_fail = True, True, True
    for N in range(1, 4):
        for j in range(0, N + 1):
            deg, rem = tq_remainder(N, j)
            if deg != j:
                ok_deg = False
            if rem != 0:
                ok_rem = False
            if j >= 1:
                _, rem2 = tq_remainder(N, j, sgn=-1)
                if rem2 == 0:
                    flipped_fail = False
    report("Sec 5.7 [sl2ex] Q_1(z,u) on w_j has degree exactly j in z, N<=3", ok_deg)
    report("Sec 5.7 [sl2ex] + Thm 5.11 [fdcase]: TQ numerator divisible by Q_1 (remainder 0 => Bethe equations [bae sl2]), N<=3, all j", ok_rem)
    report("control: with (q-1/q)^r -> (-(q-1/q))^r in Q_1 the remainder is NOT 0 for every N<=3, j>=1", flipped_fail)


def main():
    check_kr()
    check_exkr_vs_recu()
    check_Lplus()
    r_printed, r_fixed = check_Rplus()
    lbar_printed = check_Lbarplus()
    check_sl2ex_misprint()
    check_geom()
    check_exppol1()
    check_tq()
    print()
    fails = [n for n, ok in RESULTS if not ok]
    print("%d checks, %d FAIL" % (len(RESULTS), len(fails)))
    for n in fails:
        print("   FAIL: " + n)
    expected = {
        "Example 3.15 R^+_{1,a} AS PRINTED: [x+_0,x-_1] v*_j = phi+_1 v*_j/(q-1/q), j<=5",
        "Example 3.16 Lbar^+_{1,a} AS PRINTED vs the paper's displayed relation (6.28) [drinfeldun], m=1, j<=5",
        "Sec 5.7 [sl2ex] AS PRINTED: (x+_{1,-1}k_1)^r k_1^m w_j = q^{r(N-2)-m(N-2j)} w_{j-r}",
    }
    print("discrepancies found in the paper's printed formulas: %d (expected by this audit: 3)" % len(fails))
    sys.exit(0 if set(fails) == expected else 1)


if __name__ == "__main__":
    main()
