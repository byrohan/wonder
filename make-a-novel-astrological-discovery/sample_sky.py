"""Cache one year per file, with an explicit ephemeris, time grid and body order."""

import argparse
import os
from pathlib import Path
import time

import numpy as np

from sky import JplSky, NAMES, moshier, noon_jd


def cache_path(directory, engine, minutes, year):
    return Path(directory) / f'{engine}-tt-{minutes}min-{year:04d}.npy'


def year_grid(year, minutes):
    if minutes < 1 or 1440 % minutes:
        raise ValueError('The step must divide one day in minutes.')
    start = noon_jd(year) - 0.5
    days = noon_jd(year + 1) - noon_jd(year)
    return start + np.arange(days * (1440 // minutes)) * (minutes / 1440)


def generate(directory, first, stop, minutes, kernel=None):
    engine = 'de440s' if kernel else 'moshier'
    if kernel and (first < 1850 or stop > 2150):
        raise ValueError('Use full calendar years 1850–2149 for this DE440s grid.')
    if first >= stop:
        raise ValueError('Stop year must exceed first year.')
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    compute = JplSky(kernel).positions if kernel else moshier
    for year in range(first, stop):
        jds = year_grid(year, minutes)
        path = cache_path(directory, engine, minutes, year)
        if path.exists():
            values = np.load(path, mmap_mode='r', allow_pickle=False)
            if values.shape != (len(jds), len(NAMES)) or values.dtype != np.float64:
                raise ValueError(f'Invalid cached shape or type in {path}.')
            continue
        start = time.monotonic()
        values = compute(jds)
        if not np.all(np.isfinite(values) & (values >= 0) & (values < 360)):
            raise ValueError(f'Invalid ecliptic longitude in {year}.')
        temp = path.with_suffix(f'.{os.getpid()}.tmp')
        with temp.open('wb') as output:
            np.save(output, values)
        temp.replace(path)
        print(f'{engine} {year}: {len(jds)} epochs in {time.monotonic() - start:.2f}s', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory')
    p.add_argument('first', type=int)
    p.add_argument('stop', type=int, help='Exclusive stop year')
    p.add_argument('--minutes', type=int, default=5)
    p.add_argument('--jpl', metavar='DE440S_BSP')
    args = p.parse_args()
    generate(args.directory, args.first, args.stop, args.minutes, args.jpl)
