"""Measure hourly speed diagnostics for the assumptions used in the interval search."""

import argparse
import json
import numpy as np
import swisseph as swe

from dual_zodiac import lahiri
from sky import NAMES, noon_jd


def audit(first, stop):
    maximum = np.zeros(len(NAMES))
    grid_max = 0.0
    prev = None
    n = 0
    for year in range(first, stop):
        times = noon_jd(year) - 0.5 + np.arange((noon_jd(year + 1) - noon_jd(year)) * 24) / 24
        for b in range(len(NAMES)):
            speeds = np.fromiter(
                (swe.calc(float(t), b, swe.FLG_MOSEPH | swe.FLG_SPEED)[0][3] for t in times),
                dtype=float,
                count=len(times),
            )
            maximum[b] = max(maximum[b], np.max(np.abs(speeds)) / 24)
        grid = lahiri(times)
        extended = np.r_[prev, grid] if prev is not None else grid
        differences = np.abs((np.diff(extended) + 180) % 360 - 180)
        grid_max = max(grid_max, float(differences.max()))
        prev = grid[-1]
        n += len(times)
    return dict(
        first=first,
        stop_exclusive=stop,
        hourly_epochs=n,
        maximum_sampled_body_speed_deg_per_hour=dict(zip(NAMES, maximum.tolist())),
        max_one_hour_grid_displacement_deg=grid_max,
        assumed_body_bound_deg_per_hour=2.0,
        assumed_grid_bound_deg_per_hour=0.001,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--first", type=int, default=675)
    p.add_argument("--stop", type=int, default=2050)
    a = p.parse_args()
    print(json.dumps(audit(a.first, a.stop), indent=2))
