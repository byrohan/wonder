#!/usr/bin/env python3
"""Which sign of the R^- factor in Example 7.1 of arXiv:1308.3444v4 is
compatible with the paper's own coproduct?

Example 7.1 prints, for sl2,
    R = R^+ R^0 R^- R^oo,
    R^+ = prod_{m>=0} exp_q((q^-1 - q) x+_m (x) x-_{-m}),
    R^- = prod_{m>0}  exp_q(eps (q - q^-1) k^-1 x-_m (x) x+_{-m} k),   eps = +1 as printed,
    R^0 = exp(-(q-q^-1) sum_{m>0} m/([m](q^m+q^-m)) h_m (x) h_{-m}),  R^oo = q^{-t_oo}.

We evaluate it on L(Y_{1,a/q}) (x) L(Y_{1,b/q}) (two 2-dimensional modules,
actions taken from Example 3.12 with k = 1), where every q-exponential is
1 + x and the sums over m are geometric in t = a/b, and test the
intertwining property with the paper's coproduct (Section 2.1)
    Delta(e_i) = e_i (x) 1 + k_i (x) e_i,   Delta(f_i) = f_i (x) k_i^-1 + 1 (x) f_i
for x in {e_1, f_1, e_0, f_0}, for eps = +1 and eps = -1 and for both
directions  R Delta = Delta^op R  and  R Delta^op = Delta R.
An overall scalar function of t does not matter and is dropped.
"""
import sympy as sp

q, a, b = sp.symbols("q a b")
t = a / b
D = q - 1 / q
kron = sp.kronecker_product
E = sp.Matrix([[0, 1], [0, 0]])      # x+_0 : w_1 -> w_0
F = sp.Matrix([[0, 0], [1, 0]])      # x-_0 : w_0 -> w_1
K = sp.diag(q, 1 / q)
I2 = sp.eye(2)


def gens(c):
    """Chevalley generators on W_{1, c/q} (Example 3.12, k=1, parameter c):
    x+_r w_1 = c^r w_0, x-_r w_0 = c^r w_1;  e_0 = k^-1 x-_1, f_0 = x+_{-1} k."""
    return {"e1": E, "f1": F, "e0": c * K.inv() * F, "f0": E * K / c, "k1": K, "k0": K.inv()}


def R(eps):
    Rp = sp.eye(4) + (-D) / (1 - t) * kron(E, F)                       # sum_{m>=0} t^m
    Rm = sp.eye(4) + eps * D * t / (1 - t) * kron(K.inv() * F, E * K)  # sum_{m>0} t^m
    # R^0 up to a scalar: ratios computed from h_m, h_{-m} eigenvalues of Example 3.12
    R0 = sp.diag(1, (1 - t / q**2) / (1 - t), (1 - t) / (1 - t * q**2), 1)
    Roo = sp.diag(1, q, q, 1)                                          # q^{-t_oo} * q^{1/2}
    return Rp * R0 * Rm * Roo


def delta(name, A, B):
    i = name[1]
    if name[0] == "e":
        return kron(A[name], I2) + kron(A["k" + i], B[name])
    return kron(A[name], B["k" + i].inv()) + kron(I2, B[name])


def delta_op(name, A, B):
    i = name[1]
    if name[0] == "e":
        return kron(I2, B[name]) + kron(A[name], B["k" + i])
    return kron(A["k" + i].inv(), B[name]) + kron(A[name], I2)


def zero(M):
    return all(sp.cancel(sp.together(x)) == 0 for x in M)


def main():
    A, B = gens(a), gens(b)
    res = {}
    for eps in (+1, -1):
        Rm = R(eps)
        d1 = all(zero(Rm * delta(n, A, B) - delta_op(n, A, B) * Rm) for n in ("e1", "f1", "e0", "f0"))
        d2 = all(zero(Rm * delta_op(n, A, B) - delta(n, A, B) * Rm) for n in ("e1", "f1", "e0", "f0"))
        res[eps] = (d1, d2)
        print("eps = %+d (%s):  R Delta = Delta^op R : %s ;  R Delta^op = Delta R : %s"
              % (eps, "as printed" if eps == 1 else "sign flipped", d1, d2))
        if not (d1 or d2):
            for n in ("e1", "f1", "e0", "f0"):
                print("      %s:  R Delta = Delta^op R %s ; R Delta^op = Delta R %s" % (
                    n, zero(Rm * delta(n, A, B) - delta_op(n, A, B) * Rm),
                    zero(Rm * delta_op(n, A, B) - delta(n, A, B) * Rm)))
    return res


if __name__ == "__main__":
    main()
