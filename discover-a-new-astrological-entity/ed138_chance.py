"""Look-elsewhere check for the ED138-Jupiter 23-point figure. Mean-motion
model: after n Jupiter-body conjunctions the vertex moves by wrap(n*360*S/P)
deg in n*S years (S = synodic period). For orbital periods P drawn uniformly
in 200-400 y (the range of large classical TNOs), how often does some n <= 30
(whose figure fits >= 3 returns in 1200 y) give a J2000 drift at least as
slow as ED138's measured +0.97 deg/c?"""
import numpy as np
PJ = 11.862615
rng = np.random.default_rng(2)
P = rng.uniform(200, 400, 200000)
S = 1 / (1 / PJ - 1 / P)
best = np.full(P.size, np.inf)
for n in range(1, 31):
    ok = 3 * n * S <= 1200
    d = (n * 360 * S / P + 180) % 360 - 180
    dr = np.abs(d / (n * S) * 100)
    best = np.where(ok, np.minimum(best, dr), best)
print(f"fraction of random outer bodies with a Jupiter figure drifting <= 0.97 deg/c (J2000): {np.mean(best <= 0.97):.3f}")
print(f"fraction beating the Venus pentagram (<= 28.74 deg/c): {np.mean(best <= 28.74):.3f}")
