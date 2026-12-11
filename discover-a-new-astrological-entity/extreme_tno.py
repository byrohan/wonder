"""Is there an unseen planet? Clustering of extreme trans-Neptunian orbits.

Fetches every TNO/centaur-class orbit with perihelion q > 30 AU and a > AMIN
from the JPL SBDB (condition code <= 5) and measures the clustering of the
longitude of perihelion (varpi) and of the orbit poles. A Rayleigh test gives
the chance that uniformly random orientations cluster this much. This test
ignores survey selection bias, which is known to be large for these bodies
(e.g. Shankman et al. 2017, Napier et al. 2021), so a small p here is a
necessary, not a sufficient, sign of a planet.
If varpi clusters, the Planet-Nine hypothesis puts the planet's perihelion
anti-aligned (varpi + 180). With a Brown & Batygin (2021)-style orbit
(a 380 AU, e 0.2, i 16 deg) and an unknown mean anomaly, the script prints the
time-weighted distribution of its heliocentric ecliptic longitude by sign.
Usage: extreme_tno.py [AMIN=250]"""
import json, os, sys, urllib.parse
import numpy as np
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
AMIN = float(sys.argv[1]) if len(sys.argv) > 1 else 250
path = os.path.join(HERE, "data", "extreme_tno.json")
if not os.path.exists(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    q = {"fields": "full_name,pdes,a,e,q,i,om,w,H,condition_code,data_arc",
         "sb-cdata": json.dumps({"AND": ["q|GT|30", "a|GT|150", "condition_code|LE|5"]})}
    open(path, "w").write(nbody.urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/sbdb_query.api?" + urllib.parse.urlencode(q),
                                                       timeout=180, context=nbody.ctx()).read().decode())
d = json.load(open(path))
R = [dict(zip(d["fields"], r)) for r in d["data"]]
R = [r for r in R if float(r["a"]) > AMIN and float(r["e"]) < 1]
a = np.array([float(r["a"]) for r in R]); inc = np.radians([float(r["i"]) for r in R])
om = np.radians([float(r["om"]) for r in R]); w = np.radians([float(r["w"]) for r in R])
pom = (om + w) % (2 * np.pi)
n = len(R)


def rayleigh(ang):
    Rbar = abs(np.exp(1j * ang).mean()); z = n * Rbar ** 2
    p = np.exp(-z) * (1 + (2 * z - z ** 2) / (4 * n) - (24 * z - 132 * z ** 2 + 76 * z ** 3 - 9 * z ** 4) / (288 * n ** 2))
    return np.degrees(np.angle(np.exp(1j * ang).mean())) % 360, Rbar, max(p, 0)


mp, Rp, pp = rayleigh(pom); mo, Ro, po = rayleigh(om)
poles = np.c_[np.sin(inc) * np.sin(om), -np.sin(inc) * np.cos(om), np.cos(inc)]
P = poles.mean(0); Rpole = np.linalg.norm(P)
# Monte Carlo for pole clustering: keep each body's inclination, randomise its node
rng = np.random.default_rng(3)
o2 = rng.uniform(0, 2 * np.pi, (20000, n))
sim = np.linalg.norm(np.stack([np.sin(inc) * np.sin(o2), -np.sin(inc) * np.cos(o2), np.broadcast_to(np.cos(inc), o2.shape)], -1).mean(1), axis=1)
p_pole = np.mean(sim >= Rpole)
pole_i = np.degrees(np.arccos(P[2] / Rpole)); pole_om = np.degrees(np.arctan2(P[0], -P[1])) % 360
print(f"{n} TNOs with q > 30 AU, a > {AMIN:.0f} AU (SBDB, condition code <= 5)")
print(f"longitude of perihelion: mean {mp:.1f} deg, R = {Rp:.2f}, Rayleigh p = {pp:.2g}")
print(f"longitude of node:       mean {mo:.1f} deg, R = {Ro:.2f}, Rayleigh p = {po:.2g}")
print(f"mean orbit pole: i = {pole_i:.1f} deg, node = {pole_om:.1f} deg; random-node Monte Carlo p = {p_pole:.3f}")
SIGNS = ["Ari", "Tau", "Gem", "Can", "Leo", "Vir", "Lib", "Sco", "Sag", "Cap", "Aqu", "Pis"]
# Planet-Nine-like orbit anti-aligned with the cluster
a9, e9, i9 = 380.0, 0.2, np.radians(16.0)
pom9 = np.radians(mp + 180); om9 = np.radians(pole_om)  # node near the cluster's mean pole
w9 = pom9 - om9
M = np.linspace(0, 2 * np.pi, 20000, endpoint=False)  # uniform in time
E = M.copy()
for _ in range(50):
    E = M + e9 * np.sin(E)
nu = 2 * np.arctan2(np.sqrt(1 + e9) * np.sin(E / 2), np.sqrt(1 - e9) * np.cos(E / 2))
u = w9 + nu
lon = np.degrees(np.arctan2(np.sin(u) * np.cos(i9), np.cos(u)) + om9) % 360  # heliocentric ecliptic J2000
r = a9 * (1 - e9 * np.cos(E))
h = np.bincount((lon // 30).astype(int), minlength=12) / lon.size
print(f"anti-aligned planet: perihelion longitude {np.degrees(pom9) % 360:.1f} deg, aphelion longitude {(np.degrees(pom9) + 180) % 360:.1f} deg")
print("time-weighted chance by sign (heliocentric, J2000): " + "  ".join(f"{s} {100 * x:.0f}%" for s, x in zip(SIGNS, h)))
far = r > a9
print(f"while farther than a ({100 * far.mean():.0f}% of the time) it lies at {np.percentile(lon[far], 5):.0f}..{np.percentile(lon[far], 95):.0f} deg (5-95%)")
with open(os.path.join(HERE, "out", "extreme_tno.csv"), "w") as fh:
    fh.write("name,a,e,q,i,node,argperi,varpi\n")
    for r_, p_ in zip(R, np.degrees(pom)):
        fh.write(f"{r_['full_name'].strip()},{r_['a']},{r_['e']},{r_['q']},{r_['i']},{r_['om']},{r_['w']},{p_:.1f}\n")
