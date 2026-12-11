#!/usr/bin/env python3
"""A real non-simply-laced model: the twisted, inhomogeneous so(5) (type B2) rational vertex model.
Purpose: decide on an actual transfer matrix which neighbour coupling is right in the Bethe equations,
the one printed in (5.23) of arXiv:1308.3444v4 (shift C_li) or the one the residues give (shift B_li = (alpha_l,alpha_i)).
This is the rational (Yangian) degeneration of the paper's setting, q^k -> additive shift k*eta; the question
"C_li or B_li" survives that limit unchanged.  Nothing is taken from memory without a test:
  * R(u) = 1 + P/u - K/(u+3/2): the Yang-Baxter equation is checked numerically;
  * t(u) = tr_0 D_0 R_01(u-th_1)...R_0L(u-th_L), D = diag(t1,t2,1,1/t2,1/t1): [t(u),t(u')] = 0 is checked;
  * dressing = the q-character of the 5-dimensional module computed from the paper's A_{i,a} (node 1 long, 2 short):
        Y1(0), Y1(4)^-1 Y2(1)Y2(3), Y2(1)Y2(5)^-1, Y1(2)Y2(3)^-1Y2(5)^-1, Y1(6)^-1
    with Y_i(s) -> Q_i(u+(s-d_i)eta)/Q_i(u+(s+d_i)eta)  (the substitution (5.20)); vacuum parts are read off the
    true highest-weight eigenvalue.  That this ansatz reproduces true eigenvalues is tested at 12 points u not used
    in the fit (it is the rational analogue of Theorem 5.11 in type B2).
Then, for every eigenvalue matched, the Bethe equation of the short node 2 is evaluated at the fitted roots with
the neighbour (long node 1) shift taken as B_12*eta = 2 eta and as C_12*eta = 1 eta (the printed form).
Double precision (numpy); thresholds 1e-8."""
import sys
import numpy as np

N = 5; KAPPA = 1.5
I2 = np.eye(N * N).reshape(N, N, N, N)                 # [a,b,a',b']
P = np.einsum("ad,bc->abcd", np.eye(N), np.eye(N))     # P e_c (x) e_d = e_d (x) e_c
J = np.fliplr(np.eye(N))
K = np.einsum("ab,cd->abcd", J, J)                     # K[a,b,c,d] = delta_{b,bar a} delta_{d,bar c}


def R(u):
    return I2 + P / u - K / (u + KAPPA)


def mat(T):
    return T.reshape(N * N, N * N)


def e12(M):
    return np.kron(mat(M), np.eye(N))


def e23(M):
    return np.kron(np.eye(N), mat(M))


def e13(M):
    T = np.einsum("acdf,be->abcdef", M, np.eye(N))      # acts on factors 1,3
    return T.reshape(N**3, N**3)


u1, u2 = 0.37, 1.21
ybe = e12(R(u1 - u2)) @ e13(R(u1)) @ e23(R(u2)) - e23(R(u2)) @ e13(R(u1)) @ e12(R(u1 - u2))
ybe_ok = np.abs(ybe).max() < 1e-12
print("Yang-Baxter equation for R(u) = 1 + P/u - K/(u+3/2):", ybe_ok)

D = np.array([1.7, 0.6, 1.0, 1 / 0.6, 1 / 1.7])


def monodromy(u, th):
    """T[a,b] = matrix on the quantum space; returned as array [a, b, i, j]."""
    L = len(th); dq = 1
    T = np.eye(N, dtype=complex).reshape(N, N, 1, 1)
    for k in range(L):
        Rk = R(u - th[k])                                # [a,i,c,j]: aux a<-c, quantum i<-j
        T = np.einsum("acxy,cbij->abxiyj", T, Rk.transpose(0, 2, 1, 3).astype(complex))
        dq *= N
        T = T.reshape(N, N, dq, dq)
    return T


def transfer(u, th):
    return np.einsum("a,aaij->ij", D, monodromy(u, th))


def vac(u, th):
    T = monodromy(u, th)
    return np.array([T[a, a, 0, 0] for a in range(N)])


def ansatz(u, th, w, y, eta):
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    dress = [Q1(u - 2 * eta) / Q1(u + 2 * eta),
             Q1(u + 6 * eta) * Q2(u) / (Q1(u + 2 * eta) * Q2(u + 4 * eta)),
             Q2(u) * Q2(u + 6 * eta) / (Q2(u + 2 * eta) * Q2(u + 4 * eta)),
             Q1(u) * Q2(u + 6 * eta) / (Q1(u + 4 * eta) * Q2(u + 2 * eta)),
             Q1(u + 8 * eta) / Q1(u + 4 * eta)]
    return np.sum(D * vac(u, th) * np.array(dress))


def bethe_node2(yk, th, w, y, eta, cross):
    """Residues of terms 2 and 3 at Q2(u+4 eta)=0, u = yk-4 eta:  D2 vac2 Q1(u+6eta)/Q1(u+2eta) + D3 vac3 Q2(u+6eta)/Q2(u+2eta) = 0.
    Written as LHS/RHS (=1 when it holds) with the neighbour factor Q1(yk+cross*eta)/Q1(yk-cross*eta):
    cross = 2 (B_12) is the residue condition itself, cross = 1 (C_12) the printed analogue."""
    u = yk - 4 * eta; v = vac(u, th)
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    lhs = D[1] * v[1] / (D[2] * v[2])
    rhs = -Q2(u + 6 * eta) / Q2(u + 2 * eta) * Q1(yk - cross * eta) / Q1(yk + cross * eta)
    return lhs / rhs


def bethe_node1(wk, th, w, y, eta, cross):
    """Control at the long node 1, where the print is right (C_21 = B_21 = -2).  Residues of terms 1 and 2 at
    Q1(u+2 eta)=0, u = wk-2 eta:  D1 vac1 Q1(u-2eta) + D2 vac2 Q1(u+6eta) Q2(u)/Q2(u+4eta) = 0, neighbour factor
    Q2(wk-cross*eta)/Q2(wk+cross*eta) with cross = 2 (= -C_21 = -B_21); cross = 1 is a wrong-shift control."""
    u = wk - 2 * eta; v = vac(u, th)
    Q1 = lambda x: np.prod([x - r for r in w]); Q2 = lambda x: np.prod([x - r for r in y])
    lhs = D[0] * v[0] / (D[1] * v[1])
    rhs = -Q1(u + 6 * eta) / Q1(u - 2 * eta) * Q2(wk - cross * eta) / Q2(wk + cross * eta)
    return lhs / rhs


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
results = []; controls = []; ok = ybe_ok; fits = 0
PTS = [0.313 + 0.2j, -0.77 + 0.1j, 1.19 - 0.3j, 2.03 + 0.4j, -1.41 - 0.2j, 0.05 + 0.6j]
EXTRA = [0.9, -0.2 + 0.3j, 1.7, -2.3, 3.1 + 1j, 0.61, -0.93 - 0.5j, 2.6, -3.3, 4.2, 0.17 + 0.9j, 1.05]
for th in ([0.0], [0.0, 0.45]):
    L = len(th)
    ta, tb = transfer(0.731, th), transfer(-1.913, th)
    comm = np.abs(ta @ tb - tb @ ta).max() < 1e-9
    ok = ok and comm
    print("L=%d: transfer matrices commute: %s" % (L, comm))
    E, V = np.linalg.eig(ta + 0.37 * tb)
    for col in range(N**L):
        vec = V[:, col]
        if np.abs(ta @ vec - (vec.conj() @ ta @ vec) / (vec.conj() @ vec) * vec).max() > 1e-8:
            continue                                     # not a clean joint eigenvector (degenerate), skip
        big = int(np.argmax(np.abs(vec)))
        idx = [(big // N**(L - 1 - k)) % N for k in range(L)]
        m1 = sum([0, 1, 1, 1, 2][a] for a in idx); m2 = sum([0, 0, 1, 2, 2][a] for a in idx)
        if m1 + m2 == 0 or m1 + m2 > 4 or (L == 2 and (m1, m2) not in ((1, 1), (2, 1))):
            continue
        lam = lambda u: (transfer(u, th) @ vec)[big] / vec[big]
        pts = PTS[:m1 + m2]; target = np.array([lam(p) for p in pts])
        found = None
        for eta in (0.25,):          # eta = -1/4, +-1/2 do not fit even the one-root sector (checked separately)
            if found:
                break
            f = lambda r: np.array([ansatz(p, th, r[:m1], r[m1:], eta) for p in pts]) - target
            for seed in range(400 if L == 1 else 60):
                x0 = rng.normal(size=m1 + m2) * 1.5 + 1j * rng.normal(size=m1 + m2) * 0.7
                sol = newton(f, x0)
                if sol is None:
                    continue
                w, y = sol[:m1], sol[m1:]
                resid = max(abs(ansatz(p, th, w, y, eta) - lam(p)) / (1 + abs(lam(p))) for p in EXTRA)
                if resid < 1e-8:
                    found = (eta, w, y, resid); break
        if not found:
            print("   L=%d (m1,m2)=(%d,%d): no fit found (skipped)" % (L, m1, m2)); continue
        fits += 1
        eta, w, y, resid = found
        line = "   L=%d (m1,m2)=(%d,%d) eta=%+.2f: ansatz = true eigenvalue at 12 unused points (err %.1e)" % (L, m1, m2, eta, resid)
        if m1 >= 1 and m2 >= 1:
            dB = max(abs(bethe_node2(yk, th, w, y, eta, 2) - 1) for yk in y)
            dC = max(abs(bethe_node2(yk, th, w, y, eta, 1) - 1) for yk in y)
            line += " ; node-2 Bethe |LHS/RHS-1|: B_12 shift %.1e , printed C_12 shift %.1e" % (dB, dC)
            results.append((dB, dC))
            n2 = max(abs(bethe_node1(wk, th, w, y, eta, 2) - 1) for wk in w)
            n1 = max(abs(bethe_node1(wk, th, w, y, eta, 1) - 1) for wk in w)
            controls.append((n2, n1))
            line += " ; node-1 control: printed shift (C_21=B_21) %.1e , wrong shift %.1e" % (n2, n1)
        print(line, flush=True)

good = len(results) >= 2 and all(dB < 1e-6 and dC > 1e-3 for dB, dC in results) and all(a < 1e-6 and b > 1e-3 for a, b in controls)
print("eigenvalues fitted: %d ; with roots of both kinds: %d ; B_li form holds and printed C_li form fails on all of them: %s" % (fits, len(results), good))
sys.exit(0 if (ok and good) else 1)
