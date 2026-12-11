#!/usr/bin/env python3
"""The trigonometric model itself (not its rational limit): quantum affine algebra of type C2^(1) = B2 in the
paper's labelling (node 1 long, node 2 short), auxiliary and quantum spaces the 4-dimensional evaluation module.

Nothing is taken from memory:
  * Chevalley generators on V(z): e_s = E12-E34, e_l = E23, e_0 = z E41 and transposes, k_i = q_i^{h_i},
    q_s = q, q_l = q_0 = q^2; the relations [e_i,f_j] = delta_ij (k_i-k_i^-1)/(q_i-q_i^-1) are asserted.
  * R(z1/z2) on V(z1) (x) V(z2) is the null vector of the linear system R Delta(x) = Delta^op(x) R for all nine
    generators, coproduct of arXiv:1308.3444 (Delta(e) = e(x)1 + k(x)e, Delta(f) = f(x)k^-1 + 1(x)f).
    The null space is asserted to be one-dimensional; the Yang-Baxter equation and [t(z),t(z')] = 0 are checked.
  * t(z) = tr_0 D_0 R_01(z/th_1)...R_0L(z/th_L), D = diag(t1,t2,1/t2,1/t1).
  * ansatz = chi_q(L(Y_{2,a})) = Y2(0) + Y2(2)^-1 Y1(1) + Y1(5)^-1 Y2(4) + Y2(6)^-1 from the paper's A_{i,a}, with
    Y_i(s) -> Q_i(z p^{s-d_i})/Q_i(z p^{s+d_i}) as in (5.20), Q(x) = prod(1 - x/root), p = q^c, and the constant of
    term a equal to q^{sigma (eps_a, beta)}, beta = m1 alpha_1 + m2 alpha_2;  (c, sigma) are scanned on the
    one-root sector and then frozen.  The ansatz is compared with true eigenvalues at 12 unused points.
  * short-node Bethe equation with neighbour shift p^{2} (B_12) and p^{1} (the printed C_12); long-node control."""
import sys
import numpy as np

# usage: python3 trig_c2_chain.py [q t1 t2]   (defaults 1.3 1.7 0.6)
ARGS = [float(x) for x in sys.argv[1:4]] if len(sys.argv) >= 4 else [1.3, 1.7, 0.6]
q = ARGS[0]; N = 4
E = lambda i, j: np.outer(np.eye(N)[i - 1], np.eye(N)[j - 1])
hs = np.diag([1., -1, 1, -1]); hl = np.diag([0., 1, -1, 0]); h0 = np.diag([-1., 0, 0, 1])


def gens(z):
    es, fs = E(1, 2) - E(3, 4), E(2, 1) - E(4, 3)
    el, fl = E(2, 3), E(3, 2)
    e0, f0 = z * E(4, 1), E(1, 4) / z
    ks = np.diag(q ** np.diag(hs)); kl = np.diag(q ** (2 * np.diag(hl))); k0 = np.diag(q ** (2 * np.diag(h0)))
    return [(es, fs, ks, q), (el, fl, kl, q * q), (e0, f0, k0, q * q)]


G = gens(0.7)
rel = all(np.allclose(G[i][0] @ G[j][1] - G[j][1] @ G[i][0], (G[i][2] - np.linalg.inv(G[i][2])) / (G[i][3] - 1 / G[i][3]) if i == j else 0)
          for i in range(3) for j in range(3))
print("[e_i, f_j] relations on V(z):", rel)


def Rm(z1, z2):
    A, B = gens(z1), gens(z2); I = np.eye(N); rows = []
    for (e, f, k, _), (e2, f2, k2, _) in zip(A, B):
        ki, k2i = np.linalg.inv(k), np.linalg.inv(k2)
        for d, dop in ((np.kron(e, I) + np.kron(k, e2), np.kron(e, k2) + np.kron(I, e2)),
                       (np.kron(f, k2i) + np.kron(I, f2), np.kron(f, I) + np.kron(ki, f2)),
                       (np.kron(k, k2), np.kron(k, k2))):
            # R d - dop R = 0  as a linear map on vec(R) (row-major): (I (x) d^T) - (dop (x) I)
            rows.append(np.kron(np.eye(N * N), d.T) - np.kron(dop, np.eye(N * N)))
    M = np.vstack(rows); u, s, vt = np.linalg.svd(M)
    assert s[-1] < 1e-9 * s[0] and s[-2] > 1e-6 * s[0], "intertwiner must be unique"
    R = vt[-1].conj().reshape(N * N, N * N)     # null vector of M is the conjugate of the last row of V^H (matters for complex z)
    assert np.abs(M @ R.reshape(-1)).max() < 1e-9 * s[0]
    return (R / R[0, 0]).reshape(N, N, N, N)                    # [a,i,b,j]


a_, b_, c_ = 0.7, 1.9, 0.4
m = lambda T: T.reshape(N * N, N * N)
e12 = lambda T: np.kron(m(T), np.eye(N)); e23 = lambda T: np.kron(np.eye(N), m(T))
e13 = lambda T: np.einsum("acdf,be->abcdef", T, np.eye(N)).reshape(N**3, N**3)
ybe = np.abs(e12(Rm(a_, b_)) @ e13(Rm(a_, c_)) @ e23(Rm(b_, c_)) - e23(Rm(b_, c_)) @ e13(Rm(a_, c_)) @ e12(Rm(a_, b_))).max() < 1e-9
print("unique intertwiner found; Yang-Baxter equation:", ybe)
D = np.array([ARGS[1], ARGS[2], 1 / ARGS[2], 1 / ARGS[1]])
EPS = [(1, 0), (0, 1), (0, -1), (-1, 0)]


def monodromy(z, th):
    T = np.eye(N, dtype=complex).reshape(N, N, 1, 1); dq = 1
    for t in th:
        T = np.einsum("acxy,cbij->abxiyj", T, Rm(z, t).transpose(0, 2, 1, 3).astype(complex)); dq *= N
        T = T.reshape(N, N, dq, dq)
    return T


_cache = {}
def mono(z, th):
    key = (complex(z), tuple(th))
    if key not in _cache:
        _cache[key] = monodromy(z, th)
    return _cache[key]


transfer = lambda z, th: np.einsum("a,aaij->ij", D, mono(z, th))


def terms(z, th, w, y, p, sig, m1, m2):
    T = mono(z, th); v = np.array([T[a, a, 0, 0] for a in range(N)])
    Q1 = lambda x: np.prod([1 - x / r for r in w]); Q2 = lambda x: np.prod([1 - x / r for r in y])
    beta = (m2, 2 * m1 - m2)
    kap = np.array([q ** (sig * (e[0] * beta[0] + e[1] * beta[1])) for e in EPS])
    dress = [Q2(z / p) / Q2(z * p),
             Q2(z * p**3) / Q2(z * p) * Q1(z / p) / Q1(z * p**3),
             Q1(z * p**7) / Q1(z * p**3) * Q2(z * p**3) / Q2(z * p**5),
             Q2(z * p**7) / Q2(z * p**5)]
    return D * v * kap, np.array(dress)


def ansatz(z, th, w, y, p, sig, m1, m2):
    c, d = terms(z, th, w, y, p, sig, m1, m2)
    return np.sum(c * d)


def bethe_short(yk, th, w, y, p, sig, m1, m2, c):
    co, _ = terms(yk / p, th, w, y, p, sig, m1, m2)
    Q1 = lambda x: np.prod([1 - x / r for r in w]); Q2 = lambda x: np.prod([1 - x / r for r in y])
    return (co[0] / co[1]) / (-Q2(yk * p**2) / Q2(yk / p**2) * Q1(yk / p**c) / Q1(yk * p**c))


def bethe_long(wk, th, w, y, p, sig, m1, m2, c):
    co, _ = terms(wk / p**3, th, w, y, p, sig, m1, m2)
    Q1 = lambda x: np.prod([1 - x / r for r in w]); Q2 = lambda x: np.prod([1 - x / r for r in y])
    return (co[1] / co[2]) / (-Q1(wk * p**4) / Q1(wk / p**4) * Q2(wk / p**c) / Q2(wk * p**c))


def newton(f, x0, steps=40):
    x = np.array(x0, dtype=complex)
    for _ in range(steps):
        fx = f(x); n = len(x)
        if not np.all(np.isfinite(fx)):
            return None
        if np.abs(fx).max() < 1e-12:
            return x
        Jm = np.zeros((n, n), dtype=complex)
        for k in range(n):
            h = 1e-7 * (1 + abs(x[k])); xp = x.copy(); xp[k] += h
            Jm[:, k] = (f(xp) - fx) / h
        try:
            dx = np.linalg.solve(Jm, -fx)
        except np.linalg.LinAlgError:
            return None
        nrm = np.abs(dx).max()
        x = x + dx * min(1.0, 2.0 / nrm) if nrm > 0 else x
    return x if np.abs(f(x)).max() < 1e-9 else None


rng = np.random.default_rng(20261211)
PTS = [0.313 + 0.2j, 0.77 + 0.1j, 1.19 - 0.3j, 2.03 + 0.4j]
EXTRA = [0.9, 0.2 + 0.3j, 1.7, 2.3, 3.1 + 1j, 0.61, 0.93 - 0.5j, 2.6, 3.3, 4.2, 0.17 + 0.9j, 1.05]
frozen = None; res = []; ctl = []; ok = rel and ybe
for th in ([1.0], [1.0, 1.6]):
    L = len(th)
    ta, tb = transfer(0.731, th), transfer(1.913, th)
    comm = np.abs(ta @ tb - tb @ ta).max() < 1e-8 * np.abs(ta).max() * np.abs(tb).max(); ok = ok and comm
    print("L=%d: transfer matrices commute: %s" % (L, comm))
    Ev, V = np.linalg.eig(ta + 0.37 * tb)
    order = sorted(range(N**L), key=lambda c: 0 if True else 1)
    cols = []
    for col in range(N**L):
        vec = V[:, col]
        if np.abs(ta @ vec - (vec.conj() @ ta @ vec) / (vec.conj() @ vec) * vec).max() > 1e-7 * np.abs(ta).max():
            continue
        big = int(np.argmax(np.abs(vec))); idx = [(big // N**(L - 1 - k)) % N for k in range(L)]
        m1 = sum([0, 0, 1, 1][a] for a in idx); m2 = sum([0, 1, 1, 2][a] for a in idx)
        if (m1, m2) in ((0, 1), (1, 1), (1, 2)):
            cols.append((m1 + m2, m1, m2, col, big))
    for _, m1, m2, col, big in sorted(cols):
        vec = V[:, col]
        lam = lambda z: (transfer(z, th) @ vec)[big] / vec[big]
        pts = PTS[:m1 + m2]; target = np.array([lam(p_) for p_ in pts]); found = None
        grid = [frozen] if frozen else [(c, s) for c in (1, -1, 2, -2, 0.5, -0.5) for s in (1, -1, 2, -2, 0)]
        for (c, sig) in grid:
            if found:
                break
            p = q ** c
            f = lambda r: np.array([ansatz(z_, th, r[:m1], r[m1:], p, sig, m1, m2) for z_ in pts]) - target
            for seed in range(400):
                # starting points on both sides of the unit circle and with either sign (roots can be negative)
                sol = newton(f, np.exp(rng.normal(size=m1 + m2) * 1.5) * np.exp(1j * rng.normal(size=m1 + m2) * 0.5) * rng.choice([1, -1], size=m1 + m2))
                if sol is None:
                    continue
                w, y = sol[:m1], sol[m1:]
                err = max(abs(ansatz(z_, th, w, y, p, sig, m1, m2) - lam(z_)) / (1 + abs(lam(z_))) for z_ in EXTRA)
                if err < 1e-7:
                    found = (c, sig, w, y, err); break
        if not found:
            print("   L=%d (m1,m2)=(%d,%d): no fit found (skipped)" % (L, m1, m2), flush=True); continue
        c, sig, w, y, err = found; p = q ** c
        if frozen is None:
            frozen = (c, sig); print("   scan on the first sector fixes p = q^%s, sigma = %s" % (c, sig))
        line = "   L=%d (m1,m2)=(%d,%d): ansatz = true eigenvalue at 12 unused points (err %.1e)" % (L, m1, m2, err)
        if m1 >= 1:
            dB = max(abs(bethe_short(yk, th, w, y, p, sig, m1, m2, 2) - 1) for yk in y); dC = max(abs(bethe_short(yk, th, w, y, p, sig, m1, m2, 1) - 1) for yk in y)
            c2 = max(abs(bethe_long(wk, th, w, y, p, sig, m1, m2, 2) - 1) for wk in w); c1 = max(abs(bethe_long(wk, th, w, y, p, sig, m1, m2, 1) - 1) for wk in w)
            res.append((dB, dC)); ctl.append((c2, c1))
            line += " ; short node: q^{B_12} %.1e , printed q^{C_12} %.1e ; long-node control: printed %.1e , wrong %.1e" % (dB, dC, c2, c1)
        print(line, flush=True)
good = len(res) >= 2 and all(a < 1e-5 and b > 1e-3 for a, b in res) and all(a < 1e-5 and b > 1e-3 for a, b in ctl)
print("eigenvalues with roots of both kinds: %d ; q^{B_li} form holds and printed q^{C_li} form fails on all of them: %s" % (len(res), good))
sys.exit(0 if (ok and good) else 1)
