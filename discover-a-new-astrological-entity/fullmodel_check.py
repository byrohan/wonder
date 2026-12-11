"""Model check: all eight planets as separate massive bodies plus Pluto's mass
(instead of inner planets merged into the Sun and Pluto massless), REBOUND
WHFast with a 4-day step (Mercury), +-YEARS (default 20,000). Planet and
Pluto-system states at J2000 from DE440 (barycentric, ecliptic J2000); TNO
states from data/tno_states.json (Horizons, J2000). Compares the worst
excursion of the Neptune conjunction point with the simplified model."""
import json, os, sys
import numpy as np
import rebound
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_J2000_frame
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
YEARS = float(sys.argv[1]) if len(sys.argv) > 1 else 20000
BODIES = ["15875", "689790", "38628"]
GM = {"sun": 1.0, "mercury": 1 / 6023600, "venus": 1 / 408523.7, "earth": 1 / 328900.56, "mars barycenter": 1 / 3098708.0,
      "jupiter barycenter": 1 / 1047.3486, "saturn barycenter": 1 / 3497.898, "uranus barycenter": 1 / 22902.98,
      "neptune barycenter": 1 / 19412.24, "pluto barycenter": 1 / 1.3605e8}
eph = load_file(os.path.join(HERE, "data", "de440.bsp"))
t0 = load.timescale(builtin=True).tdb_jd(2451545.0)
tno = json.load(open(os.path.join(HERE, "data", "tno_states.json")))
# Earth here = Earth-Moon barycentre carrying the Moon's mass
EMB = 1 / 328900.56 + 1 / 27068700.4


def run(years):
    sim = rebound.Simulation(); sim.G = nbody.K2
    for k, m in GM.items():
        key = "earth barycenter" if k == "earth" else k
        mm = EMB if k == "earth" else m
        pos = eph[key].at(t0)
        x = pos.frame_xyz(ecliptic_J2000_frame).au; v = pos.frame_xyz_and_velocity(ecliptic_J2000_frame)[1].au_per_d
        sim.add(m=mm, x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = len(GM)
    for b in BODIES:
        s = tno[b]; sim.add(m=0, x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
    sim.move_to_com()
    sim.integrator = "whfast"; sim.dt = 4.0 if years > 0 else -4.0
    iN, n0 = 8, len(GM)
    buf = np.zeros((sim.N, 3)); prev = None; conj = [[] for _ in BODIES]
    for s in range(1, int(abs(years) * 365.25 / 40) + 1):
        sim.integrate(s * 40.0 * np.sign(years), exact_finish_time=0)
        sim.serialize_particle_data(xyz=buf)
        rel = buf - buf[0]
        L = np.degrees(np.arctan2(rel[:, 1], rel[:, 0])) % 360
        d = nbody.wrap(L[iN] - L[n0:])
        if prev is not None:
            for j in np.where((np.sign(prev[0]) != np.sign(d)) & (np.abs(prev[0] - d) < 90))[0]:
                f = prev[0][j] / (prev[0][j] - d[j])
                conj[j].append((prev[1][j] + f * nbody.wrap(L[n0 + j] - prev[1][j])) % 360)
        prev = (d, L[n0:])
    return conj


cf, cb = run(YEARS), run(-YEARS)
for j, b in enumerate(BODIES):
    L = np.array(cb[j][::-1] + cf[j])
    print(f"{b:7s} full model (8 planets + Pluto mass): {len(L)} conjunctions, worst excursion {np.ptp(np.degrees(np.unwrap(np.radians(L)))):.1f} deg over {2 * YEARS / 1000:.0f} ky")
