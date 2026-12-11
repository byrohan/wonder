"""Reproducible geocentric ecliptic longitudes for Gregorian calendar dates in TT."""

from datetime import date
from hashlib import sha256
from pathlib import Path

import numpy as np

NAMES = ('Sun', 'Moon', 'Mercury', 'Venus', 'Mars', 'Jupiter', 'Saturn')
TEN_NAMES = NAMES + ('Uranus', 'Neptune', 'Pluto')
KERNEL_SHA256 = {
    'de441p2': '3abb17dae2d78dd34880377544aacb54892104a0d4462b322cb9f4454d4887f6',
    'de440s': 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2',
    'de441': '13757827f5db41b835a24bbd637488636ce79a8ca754062fed17844f7d5b618e',
}


def noon_jd(year):
    return date(year, 1, 1).toordinal() + 1721425


def moshier(jds, outer=False):
    import swisseph as swe

    ids = (swe.SUN, swe.MOON, swe.MERCURY, swe.VENUS, swe.MARS, swe.JUPITER, swe.SATURN)
    if outer:
        ids += (swe.URANUS, swe.NEPTUNE, swe.PLUTO)
    longitude = np.empty((len(jds), len(ids)))
    for row, jd in enumerate(jds):
        for col, body in enumerate(ids):
            position, flags = swe.calc(float(jd), body, swe.FLG_MOSEPH)
            if flags & swe.FLG_MOSEPH == 0:
                raise ValueError(f'Ephemeris flag {flags} for body {body} at {jd}.')
            longitude[row, col] = position[0]
    return longitude


class JplSky:
    def __init__(self, kernel, engine='de440s', outer=False):
        from skyfield.api import load, load_file

        path = Path(kernel)
        with path.open('rb') as stream:
            digest = sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(chunk)
        if digest.hexdigest() != KERNEL_SHA256[engine]:
            raise ValueError(f'Kernel SHA-256 mismatch for {engine}. See the download command.')
        self.eph = load_file(str(path))
        self.ts = load.timescale(builtin=True)
        self.bodies = ['sun', 'moon', 'mercury', 'venus', 'mars barycenter',
                       'jupiter barycenter', 'saturn barycenter']

        if outer:
            self.bodies.extend(['uranus barycenter', 'neptune barycenter', 'pluto barycenter'])

    def positions(self, jds):
        from skyfield.framelib import ecliptic_frame

        positions = np.empty((len(jds), len(self.bodies)))
        # Bound working-set size during the apparent-coordinate transformation.
        for i in range(0, len(jds), 256):
            time = self.ts.tt_jd(jds[i:i + 256])
            earth = self.eph['earth'].at(time)
            for b, name in enumerate(self.bodies):
                apparent = earth.observe(self.eph[name]).apparent()
                _, lon, _ = apparent.frame_latlon(ecliptic_frame)
                positions[i:i + 256, b] = lon.degrees
        return positions
