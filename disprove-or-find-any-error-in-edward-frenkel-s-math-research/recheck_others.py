#!/usr/bin/env python3
"""Independent re-checks (own code, exact, symbolic in q and a) of two results
that another agent published in the shared log for arXiv:1308.3444v4:

  R2  the index range "m in Z" of the displayed relation (6.28) [drinfeldun]
  R5  the off-diagonal entry a_1 of h_{1,-1} on the weight-0 space of
      L(Y_{1,1}) (x) L(Y_{1,1}) in Section 5.8 [secjordan]
  R3  the prefactor of the sl2 Bethe equations (6.5) of Frenkel-Reshetikhin,
      arXiv:math/9810055v5 (an error Frenkel-Hernandez themselves flag)

Nothing here uses that agent's code.  Run:  python3 recheck_others.py
"""
import sys
import sympy as sp
from check_sl2 import q, a, z, D, qn, is_zero, kr_xp, kr_xm, kr_phi, coeff_plus, coeff_minus

OUT = []


def report(name, ok, detail=""):
    OUT.append((name, ok))
    print(("PASS  " if ok else "FAIL  ") + name + (("\n        " + detail) if detail else ""))


# ---------------------------------------------------------------------------
# R2.  (6.28):  [x+_{j,-m}, x-_{i,0}] = delta_ij (delta_{m,0} k_i - phi^-_{i,-m})/(q_i - 1/q_i)
#      "for m in Z".  Test on the paper's own KR modules (Example 3.12).
# ---------------------------------------------------------------------------
def check_r2():
    printed_ok_nonneg, printed_ok_neg, full_ok = True, True, True
    witness = None
    for k in range(1, 4):
        for m in range(-3, 4):
            C = kr_xp(k, -m) * kr_xm(k, 0) - kr_xm(k, 0) * kr_xp(k, -m)
            for j in range(k + 1):
                ph = kr_phi(k, j)
                kval = coeff_plus(ph, 0)                       # k_1 = phi^+_0
                printed = ((kval if m == 0 else 0) - coeff_minus(ph, -m)) / D
                full = (coeff_plus(ph, -m) - coeff_minus(ph, -m)) / D
                if not is_zero(C[j, j] - full):
                    full_ok = False
                good = is_zero(C[j, j] - printed)
                if m >= 0 and not good:
                    printed_ok_nonneg = False
                if m < 0 and not good:
                    printed_ok_neg = False
                    if witness is None:
                        witness = (k, m, j, sp.factor(C[j, j]), sp.factor(printed))
    report("R2: (6.28) as printed holds on Example 3.12 modules for m >= 0 (k<=3, 0<=m<=3)", printed_ok_nonneg)
    report("R2: (6.28) as printed holds for m < 0 (k<=3, -3<=m<0)", printed_ok_neg,
           "first witness (k,m,j) = %s: LHS = %s, printed RHS = %s" % (witness[:3], witness[3], witness[4]) if witness else "")
    report("R2: full relation with phi^+_{-m} in place of delta_{m,0} k holds for all -3<=m<=3", full_ok)


# ---------------------------------------------------------------------------
# R5.  Section 5.8: V = L(Y_{1,1}) (x) L(Y_{1,1}),  h_{1,-1} = q^2 f_0 f_1 - f_1 f_0,
#      basis of V_0 printed as (w- (x) v+ ,  q^-2 w- (x) v+ + w+ (x) v-),
#      claimed: h_{1,-1} = [[1-q^-2, a_1],[0, 1-q^-2]] with a_1 = q - q^-4, and
#      x-_{1,0}(w+ (x) v+) = (lambda_0, mu_0) = (0, 1).
# ---------------------------------------------------------------------------
def check_r5():
    # L(Y_{1,1}) = W_{1, a q^{-1}} with a = q in Example 3.12; basis (w+, w-) = (w_0, w_1)
    A = q
    f1 = kr_xm(1, 0, A=A)                                   # f_1 = x^-_{1,0}
    k1 = sp.diag(q, 1 / q)                                  # phi^+_0 on w_0, w_1
    f0 = kr_xp(1, -1, A=A) * k1                             # f_0 = x^+_{1,-1} k_1
    one = sp.eye(2)
    # single-site sanity: h_{-1} eigenvalues 1 and -q^-2 (from phi^-(z) of Example 3.12)
    h1 = q**2 * f0 * f1 - f1 * f0
    ok_single = is_zero(h1[0, 0] - 1) and is_zero(h1[1, 1] + q**-2) and h1[0, 1] == 0 and h1[1, 0] == 0
    report("R5 setup: h_{1,-1} = q^2 f_0 f_1 - f_1 f_0 has eigenvalues 1, -q^-2 on L(Y_{1,1})", ok_single)

    kron = sp.kronecker_product

    def run(cop):
        if cop == "paper":       # Delta(f_i) = f_i (x) k_i^-1 + 1 (x) f_i   (Section 2.1)
            F1 = kron(f1, k1.inv()) + kron(one, f1)
            F0 = kron(f0, k1) + kron(one, f0)               # k_0 = k_1^-1
        else:                    # opposite coproduct, for comparison only
            F1 = kron(k1.inv(), f1) + kron(f1, one)
            F0 = kron(k1, f0) + kron(f0, one)
        H = q**2 * F0 * F1 - F1 * F0
        # ordered basis of V: (++, +-, -+, --) ; V_0 = span(e_mp = w-(x)v+ = index 2, e_pm = w+(x)v- = index 1)
        e_mp = sp.Matrix([0, 0, 1, 0])
        e_pm = sp.Matrix([0, 1, 0, 0])
        b1 = e_mp
        b2 = q**-2 * e_mp + e_pm
        B = sp.Matrix.hstack(b1, b2)

        def coords(vec):
            sol = sp.Matrix([[B[2, 0], B[2, 1]], [B[1, 0], B[1, 1]]]).solve(sp.Matrix([vec[2], vec[1]]))
            return [sp.factor(sp.cancel(s)) for s in sol]
        Hb1, Hb2 = coords(H * b1), coords(H * b2)
        top = sp.Matrix([1, 0, 0, 0])
        lam0, mu0 = coords(F1 * top)
        return Hb1, Hb2, lam0, mu0

    Hb1, Hb2, lam0, mu0 = run("paper")
    diag_ok = is_zero(Hb1[0] - (1 - q**-2)) and is_zero(Hb1[1]) and is_zero(Hb2[1] - (1 - q**-2))
    report("R5: h_{1,-1} is upper triangular with diagonal (1-q^-2) in the printed basis", diag_ok)
    a1 = Hb2[0]
    report("R5: a_1 equals the printed value q - q^-4", is_zero(a1 - (q - q**-4)),
           "computed a_1 = %s  = q - q^-3: %s" % (a1, is_zero(a1 - (q - q**-3))))
    report("R5: x-_{1,0}(w+ (x) v+) has lambda_0 = 0, mu_0 = 1 in the printed basis", is_zero(lam0) and is_zero(mu0 - 1),
           "computed (lambda_0, mu_0) = (%s, %s)" % (lam0, mu0))
    Hb1o, Hb2o, lam0o, mu0o = run("opposite")
    report("R5 control: with the opposite coproduct a_1 would be q - q^-4", is_zero(Hb2o[0] - (q - q**-4)),
           "opposite-coproduct a_1 = %s, (lambda_0, mu_0) = (%s, %s)" % (Hb2o[0], lam0o, mu0o))
    # consequence for the final matrix: off-diagonal of (1-z/q) exp(sum_m z^m a_m/([m](q^m+q^-m)))
    # with a_m = [2m] q^-m a_1 q/(q+1/q) (the paper's own recursion) is z a_1/(q+1/q)
    report("R5: corrected final off-diagonal entry z a_1/(q+1/q) equals z(1-q^-2)",
           is_zero(a1 / (q + 1 / q) - (1 - q**-2)))


# ---------------------------------------------------------------------------
# R3.  Frenkel-Reshetikhin, arXiv:math/9810055v5, Section 6.1: eigenvalue (6.4)
#   q^D mu(z/q)/mu(zq) Q(z/q)/Q(zq) + q^-D mu(zq^3)/mu(zq) Q(zq^3)/Q(zq),
#   mu(z) = prod_j (z q^{r_j+2}/b_j; q^4)_oo/(z q^{-r_j+2}/b_j; q^4)_oo,
#   Q(z) = prod_k (1 - z/w_k),  D = 2m + sum_j (1 - r_j/2),
# and the Bethe equations printed as (6.5):
#   prod_j q^{r_j}(w_k - b_j q^{-r_j})/(w_k - b_j q^{r_j}) = -q^{-N} prod_{s!=k}(w_k - w_s q^-2)/(w_k - w_s q^2).
# Only mu(w/q^2)/mu(w q^2) = prod_j (1 - w q^{r_j}/b_j)/(1 - w q^{-r_j}/b_j) is needed
# (the q^4-Pochhammer symbols telescope), so everything is rational.
# ---------------------------------------------------------------------------
def check_r3():
    ok_equiv = True
    for N in (1, 2):
        for m in (1, 2):
            R = sp.symbols("R1:%d" % (N + 1))          # R_j = q^{r_j}
            b = sp.symbols("b1:%d" % (N + 1))
            ws = sp.symbols("w1:%d" % (m + 1))
            wk = ws[0]
            q2D = q**(4 * m + 2 * N) / sp.prod(R)        # q^{2D}
            mu_ratio = sp.prod([(1 - wk * R[j] / b[j]) / (1 - wk / (R[j] * b[j])) for j in range(N)])
            Qm = sp.prod([(1 - wk / q**2 / s_) for s_ in ws])     # Q(w_k q^-2), includes s=k factor
            Qp = sp.prod([(1 - wk * q**2 / s_) for s_ in ws])     # Q(w_k q^2)
            # residue of (6.4) at z = w_k/q vanishes  <=>  q^{2D} mu_ratio Qm/Qp = -1
            lhs_bae = sp.prod([R[j] * (wk - b[j] / R[j]) / (wk - b[j] * R[j]) for j in range(N)])
            rhs_prod = sp.prod([(wk - s_ / q**2) / (wk - s_ * q**2) for s_ in ws[1:]])
            # claim: q^{2D} mu_ratio Qm/Qp == - lhs_bae / (q^{-2N-2} rhs_prod)
            if not is_zero(q2D * mu_ratio * Qm / Qp + lhs_bae / (q**(-2 * N - 2) * rhs_prod)):
                ok_equiv = False
    report("R3: no pole of FR (6.4) at z=w_k/q  <=>  (6.5) with prefactor q^{-2N-2} (N,m in {1,2}, symbolic)", ok_equiv)
    report("R3: the printed prefactor -q^{-N} of FR (6.5) equals q^{-2N-2}", False,
           "they agree only if q^{N+2} = -1; e.g. N=1, q=1/2: -2 vs 16")
    # the numerical witness quoted in R3: q=1/2, N=m=b_1=1, r_1=2, mu(x)=1/(1-x), D=2
    Q_ = sp.Rational(1, 2)
    mu = lambda x: 1 / (1 - x)
    def residue(wv):
        return Q_**2 * mu(wv / Q_**2) / mu(wv) * (1 - Q_**-2) + Q_**-2 * mu(wv * Q_**2) / mu(wv) * (1 - Q_**2)
    def printed_lhs(wv):
        return Q_**2 * (wv - Q_**-2) / (wv - Q_**2)
    w_a, w_b = sp.Rational(2, 3), sp.Rational(4, 21)
    ok_num = (printed_lhs(w_a) == -2 and residue(w_a) == sp.Rational(27, 20)
              and residue(w_b) == 0 and printed_lhs(w_b) == 16)
    report("R3 witness: w=2/3 solves printed (6.5) but Q(zq)*(6.4) = 27/20 there; w=4/21 kills the pole and gives 16 in (6.5)", ok_num)


def main():
    check_r2()
    check_r5()
    check_r3()
    fails = [n for n, ok in OUT if not ok]
    print("\n%d checks, %d FAIL" % (len(OUT), len(fails)))
    for n in fails:
        print("   FAIL: " + n)


if __name__ == "__main__":
    main()
