"""External check of the predicted 2121 Neptune-1996 TP66 conjunction using only
JPL Horizons (its own small-body integration, DE441), not our integrator.
Heliocentric: ecliptic-J2000 vectors -> longitudes -> conjunction time/longitude,
converted to the tropical zodiac with IAU 2006 precession.
Geocentric: Horizons observer quantity 31 (ecliptic longitude of date) for both."""
import urllib.parse
import numpy as np
import nbody


def hz(params):
    q = dict(format="text", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", CSV_FORMAT="'YES'", **params)
    txt = nbody.urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q),
                                      timeout=120, context=nbody.ctx()).read().decode()
    return [[x.strip() for x in l.split(",")] for l in txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]


span = dict(START_TIME="'2110-01-01'", STOP_TIME="'2132-01-01'", STEP_SIZE="'5d'")
vec = lambda c: hz(dict(COMMAND=f"'{c}'", EPHEM_TYPE="'VECTORS'", CENTER="'500@10'", VEC_TABLE="'1'", **span))
a, b = vec("8"), vec("15875;")
jd = np.array([float(r[0]) for r in a])
la = np.degrees(np.arctan2([float(r[3]) for r in a], [float(r[2]) for r in a])) % 360
lb = np.degrees(np.arctan2([float(r[3]) for r in b], [float(r[2]) for r in b])) % 360
d = nbody.wrap(la - lb)
i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0][0]
f = d[i] / (d[i] - d[i + 1]); t = jd[i] + f * 5; L = lb[i] + f * nbody.wrap(lb[i + 1] - lb[i])
T = (t - 2451545) / 36525
trop = (L + (5028.796195 * T + 1.1054348 * T * T) / 3600) % 360
print(f"Horizons heliocentric conjunction: {2000 + (t - 2451545) / 365.25:.2f}  J2000 {L:.2f}  tropical {trop:.2f} "
      f"= {trop - 210:.2f} deg Scorpio")
obs = lambda c: hz(dict(COMMAND=f"'{c}'", EPHEM_TYPE="'OBSERVER'", CENTER="'500@399'", QUANTITIES="'31'", **span))
ga, gb = obs("8"), obs("15875;")
# columns: date, solar-presence flag, lunar flag, ObsEcLon, ObsEcLat
ea = np.array([float(r[3]) for r in ga]); eb = np.array([float(r[3]) for r in gb])
dd = nbody.wrap(ea - eb)
k = np.where(np.sign(dd[:-1]) != np.sign(dd[1:]))[0]
for j in k:
    print(f"Horizons geocentric conjunction near {ga[j][0]}: ecliptic longitude of date {ea[j]:.2f} = {ea[j] - 210:.2f} deg Scorpio")
