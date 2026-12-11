"""Step 1 of the 'planetary lot' search: mean-rate scan.

A lot (Arabic part) is a zodiac point L = sum_i c_i * lon_i with integer
coefficients summing to 1 (e.g. Part of Fortune = Asc + Moon - Sun), so it
rotates with the zodiac like a real point. Here we use only planets and the
Sun (geocentric, tropical), no Ascendant, so the lot is the same for everyone
on Earth, like a planet. We look for lots that are almost stationary.

Mean geocentric tropical rates (deg per year) are measured from DE440s as the
slope of the unwrapped longitude 1850-2150. Mercury and Venus are left out
because their mean geocentric motion equals the Sun's (any lot using
Mercury - Sun is just a planet offset by Mercury's elongation). The Moon is
left out (its rate cannot be cancelled with |c| <= 2).
"""
import itertools, os
import numpy as np
from skyfield.api import load_file, load
from skyfield.framelib import ecliptic_frame

HERE = os.path.dirname(os.path.abspath(__file__))
BODIES = {"Sun": "sun", "Mars": "mars barycenter", "Jupiter": "jupiter barycenter", "Saturn": "saturn barycenter",
          "Uranus": "uranus barycenter", "Neptune": "neptune barycenter", "Pluto": "pluto barycenter"}


def geo_lons(step_days=5.0):
    eph = load_file(os.path.join(HERE, "data", "de440s.bsp"))
    ts = load.timescale(builtin=True)
    jd = np.arange(ts.utc(1850, 1, 2).tt, ts.utc(2149, 12, 30).tt, step_days)
    t = ts.tt_jd(jd)
    earth = eph["earth"]
    lon = {k: earth.at(t).observe(eph[v]).apparent().frame_latlon(ecliptic_frame)[1].degrees for k, v in BODIES.items()}
    # mean lunar node (Meeus, ch. 47), tropical
    T = (jd - 2451545.0) / 36525
    lon["Node"] = (125.0445479 - 1934.1362891 * T + 0.0020754 * T ** 2) % 360
    return jd, lon


def main():
    jd, lon = geo_lons()
    yrs = (jd - jd[0]) / 365.25
    rate = {k: np.polyfit(yrs, np.unwrap(np.radians(v)), 1)[0] * 180 / np.pi for k, v in lon.items()}
    for k, v in rate.items():
        print(f"{k:8s} {v:12.5f} deg/yr")
    names = list(rate)
    cands = []
    for m in (2, 3, 4):
        for combo in itertools.combinations(names, m):
            for cs in itertools.product((-2, -1, 1, 2), repeat=m):
                if sum(cs) != 1:
                    continue
                r = sum(c * rate[b] for c, b in zip(cs, combo))
                cands.append((abs(r), r, combo, cs))
    cands.sort()
    print(f"\n{len(cands)} lots; slowest by mean rate:")
    for a, r, combo, cs in cands[:15]:
        print(f"{r:+9.4f} deg/yr  " + " ".join(f"{c:+d}{b}" for c, b in zip(cs, combo)))
    np.save(os.path.join(HERE, "out", "lot_rates.npy"), np.array([(r, " ".join(f"{c:+d}{b}" for c, b in zip(cs, combo))) for a, r, combo, cs in cands], dtype=object), allow_pickle=True)


if __name__ == "__main__":
    main()


def wobble_of(expr, jd, lon):
    """Actual geocentric lot series: drift (deg/century) and peak-to-peak wobble about the linear trend."""
    L = np.zeros_like(jd)
    for term in expr.split():
        c, b = int(term[:2]), term[2:]
        L = L + c * np.radians(lon[b])
    u = np.degrees(np.unwrap(L % (2 * np.pi)))
    yrs = (jd - jd[0]) / 365.25
    p = np.polyfit(yrs, u, 1)
    res = u - np.polyval(p, yrs)
    return p[0] * 100, res.max() - res.min()


if __name__ == "__main__":
    jd, lon = geo_lons()
    for expr in ("-1Uranus +2Neptune", "-1Jupiter +2Uranus +1Neptune -1Node", "-1Jupiter +2Saturn +2Uranus -2Pluto"):
        d, w = wobble_of(expr, jd, lon)
        print(f"{expr:40s} drift {d:+8.2f} deg/century, peak-to-peak wobble {w:6.1f} deg")
