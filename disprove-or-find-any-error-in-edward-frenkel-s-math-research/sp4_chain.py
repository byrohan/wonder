#!/usr/bin/env python3
"""Second real model for the same question as so5_chain.py: the twisted, inhomogeneous sp(4) rational vertex model
(same algebra B2 = C2, but the auxiliary space is the 4-dimensional module of the SHORT node, a different R-matrix).
The paper says the Bethe equations must be the same for every auxiliary space V.

  * R(u) = 1 + P/u + s K/(u + kappa), K built from the symplectic form; (s, kappa) is not taken from memory:
    the script scans a small grid and keeps the pair that satisfies the Yang-Baxter equation.
  * dressing = q-character of L(Y_{2,a}) from the paper's A_{i,a} (node 1 long, node 2 short):
        Y2(0),  Y2(2)^-1 Y1(1),  Y1(5)^-1 Y2(4),  Y2(6)^-1,     Y_i(s) -> Q_i(u+(s-d_i)eta)/Q_i(u+(s+d_i)eta)
    eta is scanned over +-1/4, +-1/2; vacuum parts are read off the true highest-weight eigenvalue.
  * roots fitted at as many points as unknowns, ansatz then compared with the true eigenvalue at 12 unused points.
  * short-node Bethe equation (terms 1,2) with neighbour shift 2 eta (B_12) and 1 eta (printed C_12);
    long-node control (terms 2,3), where C_21 = B_21 = -2, with shift 2 eta and a wrong shift 1 eta."""
import sys
import numpy as np

N = 4
I2 = np.eye(N * N).reshape(N, N, N, N)
P = np.einsum("ad,bc->abcd", np.eye(N), np.eye(N))
J = np.fliplr(np.eye(N)) * np.array([1, 1, -1, -1])[:, None]      # symplectic form, J^T = -J
K = np.einsum("ab,cd->abcd", J, J)


def mk(s, kap):
    return lambda u: I2 + P / u + s * K / (u + kap)


def ybe_err(R):
    m = lambda T: T.reshape(N * N, N * N)
    e12 = lambda M: np.kron(m(M), np.eye(N)); e23 = lambda M: np.kron(np.eye(N), m(M))
    e13 = lambda M: np.einsum("acdf,be->abcdef", M, np.eye(N)).reshape(N**3, N**3)
    a, b = 0.37, 1.21
    return np.abs(e12(R(a - b)) @ e13(R(a)) @ e23(R(b)) - e23(R(b)) @ e13(R(a)) @ e12(R(a - b))).max()


cands = [(s, kap) for s in (1, -1) for kap in (1, -1, 2, -2, 3, -3) if ybe_err(mk(s, kap)) < 1e-12]
print("(s, kappa) satisfying the Yang-Baxter equation:", cands)
if len(cands) != 1:
    print("expected exactly one R-matrix"); sys.exit(1)
R = mk(*cands[0])
D = np.array([1.7, 0.6, 1 / 0.6, 1 / 1.7])


def monodromy(u, th):
    T = np.eye(N, dtype=complex).reshape(N, N, 1, 1); dq = 1
    for t in th:
        T = np.einsum("acxy,cbij->abxiyj", T, R(u - t).transpose(0, 2, 1, 3).astype(complex)); dq *= N
        T = T.reshape(N, N, dq, dq)
    return T


transfer = lambda u, th: np.einsum("a,aaij->ij", D, monodromy(u, th))


def vac(u, th):
    T = monodromy(u, th)
    return np.array([T[a, a, 0, 0] for a in range(N)])


def ansatz(u, th, w, y, e):
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    dress = [Q2(u - e) / Q2(u + e),
             Q2(u + 3 * e) / Q2(u + e) * Q1(u - e) / Q1(u + 3 * e),
             Q1(u + 7 * e) / Q1(u + 3 * e) * Q2(u + 3 * e) / Q2(u + 5 * e),
             Q2(u + 7 * e) / Q2(u + 5 * e)]
    return np.sum(D * vac(u, th) * np.array(dress))


def bethe_short(yk, th, w, y, e, c):
    u = yk - e; v = vac(u, th)
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    return (D[0] * v[0] / (D[1] * v[1])) / (-Q2(u + 3 * e) / Q2(u - e) * Q1(yk - c * e) / Q1(yk + c * e))


def bethe_long(wk, th, w, y, e, c):
    u = wk - 3 * e; v = vac(u, th)
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    return (D[1] * v[1] / (D[2] * v[2])) / (-Q1(u + 7 * e) / Q1(u - e) * Q2(wk - c * e) / Q2(wk + c * e))


def newton(f, x0, steps=40):
    x = np.array(x0, dtype=complex)
    for _ in range(steps):
        fx = f(x); n = len(x)
        if not np.all(np.isfinite(fx)):
            return None
        if np.abs(fx).max() < 1e-13:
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
    return x if np.abs(f(x)).max() < 1e-10 else None


rng = np.random.default_rng(20261211)
PTS = [0.313 + 0.2j, -0.77 + 0.1j, 1.19 - 0.3j, 2.03 + 0.4j]
EXTRA = [0.9, -0.2 + 0.3j, 1.7, -2.3, 3.1 + 1j, 0.61, -0.93 - 0.5j, 2.6, -3.3, 4.2, 0.17 + 0.9j, 1.05]
res = []; ctl = []; etas = set(); ok = True
for th in ([0.0], [0.0, 0.45]):
    L = len(th)
    ta, tb = transfer(0.731, th), transfer(-1.913, th)
    comm = np.abs(ta @ tb - tb @ ta).max() < 1e-9; ok = ok and comm
    print("L=%d: transfer matrices commute: %s" % (L, comm))
    E, V = np.linalg.eig(ta + 0.37 * tb)
    for col in range(N**L):
        vec = V[:, col]
        if np.abs(ta @ vec - (vec.conj() @ ta @ vec) / (vec.conj() @ vec) * vec).max() > 1e-8:
            continue
        big = int(np.argmax(np.abs(vec))); idx = [(big // N**(L - 1 - k)) % N for k in range(L)]
        m1 = sum([0, 0, 1, 1][a] for a in idx); m2 = sum([0, 1, 1, 2][a] for a in idx)
        if (m1, m2) not in ((0, 1), (1, 1), (1, 2)):
            continue
        lam = lambda u: (transfer(u, th) @ vec)[big] / vec[big]
        pts = PTS[:m1 + m2]; target = np.array([lam(p) for p in pts]); found = None
        for e in (0.25, -0.25, 0.5, -0.5):
            if found:
                break
            f = lambda r: np.array([ansatz(p, th, r[:m1], r[m1:], e) for p in pts]) - target
            for seed in range(60):
                sol = newton(f, rng.normal(size=m1 + m2) * 1.5 + 1j * rng.normal(size=m1 + m2) * 0.7)
                if sol is None:
                    continue
                w, y = sol[:m1], sol[m1:]
                err = max(abs(ansatz(p, th, w, y, e) - lam(p)) / (1 + abs(lam(p))) for p in EXTRA)
                if err < 1e-8:
                    found = (e, w, y, err); break
        if not found:
            print("   L=%d (m1,m2)=(%d,%d): no fit found (skipped)" % (L, m1, m2), flush=True); continue
        e, w, y, err = found; etas.add(e)
        line = "   L=%d (m1,m2)=(%d,%d) eta=%+.2f: ansatz = true eigenvalue at 12 unused points (err %.1e)" % (L, m1, m2, e, err)
        if m1 >= 1:
            dB = max(abs(bethe_short(yk, th, w, y, e, 2) - 1) for yk in y); dC = max(abs(bethe_short(yk, th, w, y, e, 1) - 1) for yk in y)
            c2 = max(abs(bethe_long(wk, th, w, y, e, 2) - 1) for wk in w); c1 = max(abs(bethe_long(wk, th, w, y, e, 1) - 1) for wk in w)
            res.append((dB, dC)); ctl.append((c2, c1))
            line += " ; short node: B_12 shift %.1e , printed C_12 shift %.1e ; long-node control: printed %.1e , wrong %.1e" % (dB, dC, c2, c1)
        print(line, flush=True)
good = len(res) >= 2 and len(etas) == 1 and all(a < 1e-6 and b > 1e-3 for a, b in res) and all(a < 1e-6 and b > 1e-3 for a, b in ctl)
print("eigenvalues with roots of both kinds: %d ; B_li form holds and printed C_li form fails on all of them: %s" % (len(res), good))
sys.exit(0 if (ok and good) else 1)
