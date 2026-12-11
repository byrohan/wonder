"""Resonant angle of a plutino, phi = 3*lambda - 2*lambda_Neptune - varpi
(barycentric osculating elements: heliocentric ones carry a ~1 deg solar-wobble term), over +-YEARS with REBOUND (nbody.py model).
Compares with published libration amplitudes (e.g. 1996 TP66: delta-phi = 7.2 deg
in arXiv:0910.0865) and links it to the conjunction point:
at a conjunction lambda = lambda_N, so lambda_conj = varpi + phi."""
import sys
import numpy as np
import rebound
import nbody

num = sys.argv[1] if len(sys.argv) > 1 else "15875"
YEARS = float(sys.argv[2]) if len(sys.argv) > 2 else 20000
st = nbody.init_states(); st.update(nbody.tno_states([num]))


def run(years):
    sim = rebound.Simulation(); sim.G = nbody.K2
    for n, (_, m) in nbody.MASSIVE.items():
        x = st[n]; sim.add(m=m, x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
    sim.N_active = 5
    x = st[num]; sim.add(m=0, x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
    sim.integrator = "whfast"; sim.dt = 20.0 if years > 0 else -20.0
    phi, pom = [], []
    for s in range(1, int(abs(years) / 10) + 1):
        sim.integrate(s * 3652.5 * np.sign(years), exact_finish_time=0)
        ps = sim.particles
        com = sim.com(last=5); oN = ps[4].orbit(primary=com); oT = ps[5].orbit(primary=com)
        phi.append(np.degrees(3 * oT.l - 2 * oN.l - oT.pomega) % 360)
        pom.append(np.degrees(oT.pomega) % 360)
    return phi, pom


pf, wf = run(YEARS); pb, wb = run(-YEARS)
phi = np.array(pb[::-1] + pf); pom = np.array(wb[::-1] + wf)
dev = nbody.wrap(phi - 180)
print(f"{num}: resonant angle phi centred on {180 + dev.mean():.1f} deg; amplitude (half range) {np.ptp(dev) / 2:.1f} deg, "
      f"full range {np.ptp(dev):.1f} deg over {2 * YEARS / 1000:.0f} ky")
print(f"perihelion longitude varpi moves {np.ptp(np.degrees(np.unwrap(np.radians(pom)))):.1f} deg over the same span")
