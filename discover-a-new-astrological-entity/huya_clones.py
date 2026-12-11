"""Usage: huya_clones.py [BODY] [VERTICES], default Huya 1 (Gonggong uses 7).
Robustness of the Neptune-Huya point to Huya's orbit: integrate clones.

JPL SBDB gives Huya sigma(a) = 0.00027 AU (29-y arc, 927 obs, condition
code 1). We use far larger offsets: semi-major axis changed by
-0.1 .. +0.1 AU (up to ~370 sigma) via the vis-viva speed change, and the
whole state rotated about the ecliptic pole by -2 .. +2 deg (shifts the
longitude, i.e. the resonant phase). Each clone is a test particle in the
same integration as nbody.py (+-20,000 y, 20-day step); we report the arc and
centre of its Neptune conjunction points in the J2000 ecliptic.
"""
import sys
import numpy as np
import nbody

BODY = sys.argv[1] if len(sys.argv) > 1 else "Huya"
NV = int(sys.argv[2]) if len(sys.argv) > 2 else 1  # vertex count of the figure

st = nbody.init_states()
if BODY not in st:  # bodies from the TNO survey, keyed by SBDB designation (e.g. 82075)
    import json, os
    st.update(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "tno_states.json"))))
x0 = np.array(st[BODY][:3]); v0 = np.array(st[BODY][3:])
xs = np.array(st["Sun"][:3]); vs = np.array(st["Sun"][3:])
GM = nbody.K2 * nbody.MASSIVE["Sun"][1]
r = np.linalg.norm(x0 - xs); v = np.linalg.norm(v0 - vs)
a0 = 1 / (2 / r - v * v / GM)
clones = {}
for da in (-0.1, -0.03, -0.01, 0.0, 0.01, 0.03, 0.1):
    v2 = GM * (2 / r - 1 / (a0 + da))
    s = np.sqrt(v2) / v
    clones[f"{BODY} da={da:+.2f}"] = list(x0) + list(vs + (v0 - vs) * s)
for rot in (-2.0, -0.5, 0.5, 2.0):
    c, sn = np.cos(np.radians(rot)), np.sin(np.radians(rot))
    R = np.array([[c, -sn, 0], [sn, c, 0], [0, 0, 1]])
    clones[f"{BODY} rot={rot:+.1f}"] = list(xs + R @ (x0 - xs)) + list(vs + R @ (v0 - vs))
st2 = {k: st[k] for k in nbody.MASSIVE}
st2.update(clones)
nbody.TEST = {k: None for k in clones}
t1, l1, names = nbody.integrate(st2, 20000, 20.0, 2)
t2, l2, _ = nbody.integrate(st2, -20000, 20.0, 2)
t = np.concatenate([t2[::-1], t1]); lon = np.concatenate([l2[::-1], l1])
iN = names.index("Neptune")
print(f"heliocentric a({BODY}) at J2000 = {a0:.3f} AU")
for j, n in enumerate(names):
    if n in nbody.MASSIVE:
        continue
    d = nbody.wrap(lon[:, iN] - lon[:, j])
    i = np.where((np.sign(d[:-1]) != np.sign(d[1:])) & (np.abs(d[:-1] - d[1:]) < 90))[0]
    f = d[i] / (d[i] - d[i + 1])
    L = (lon[i, j] + f * nbody.wrap(lon[i + 1, j] - lon[i, j])) % 360
    exc = [np.ptp(np.degrees(np.unwrap(np.radians(L[j::NV])))) for j in range(NV)]
    cc = np.degrees(np.angle(np.exp(1j * np.radians(L)).mean())) % 360
    print(f"{n:20s} conj {len(L):3d}  worst vertex excursion ({NV} vertices) {max(exc):6.1f} deg  mean lon {cc:6.1f}")
