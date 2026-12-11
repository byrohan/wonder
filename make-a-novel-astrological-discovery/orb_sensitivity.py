"""Test the event-gap endpoints under nearby angular tolerances and sidereal conventions."""

import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path

import numpy as np
import swisseph as swe

from dual_bounds import one_year
from geometry import mixed_elements
from horizons_check import jd_tt
from sky import JplSky, moshier


def convention_check():
    jd = jd_tt(datetime(2012, 8, 3, 13, 59, 17))
    ids = (swe.MOON, swe.VENUS, swe.SATURN)
    tropical = [swe.calc(jd, b, swe.FLG_MOSEPH)[0][0] for b in ids]
    rows = []
    for name, mode in [
        ("Lahiri", swe.SIDM_LAHIRI),
        ("Fagan/Bradley", swe.SIDM_FAGAN_BRADLEY),
        ("Raman", swe.SIDM_RAMAN),
        ("Krishnamurti", swe.SIDM_KRISHNAMURTI),
    ]:
        swe.set_sid_mode(mode)
        offset = swe.get_ayanamsa_ex(jd, swe.FLG_MOSEPH)[1]
        direct = [swe.calc(jd, b, swe.FLG_MOSEPH | swe.FLG_SIDEREAL)[0][0] for b in ids]
        reconstructed = (np.array(tropical) - offset) % 360
        diff = np.abs((np.array(direct) - reconstructed + 180) % 360 - 180).max()
        if diff > 1e-8:
            raise ValueError(
                "The traditional rotated frame differs from the direct sidereal positions."
            )
        rows.append(
            dict(
                convention=name,
                offset=offset,
                sidereal_longitudes=direct,
                mixed=mixed_elements(direct),
            )
        )
    return rows


def scan(first, stop, orb, model, kernels):
    if model == "jpl":
        historical = JplSky(kernels / "de441_part-1.bsp", "de441").positions
        modern = JplSky(kernels / "de440s.bsp").positions
    else:
        historical = modern = moshier
    clusters = []
    for y in range(first, stop):
        result = one_year(y, historical if y < 1900 else modern, 0.02, orb=orb)
        origin = datetime(y, 1, 1)
        for r in result["clusters"]:
            lo, hi = r["outer_seconds"]
            guaranteed = sum(b - a for a, b in r["inner_seconds"])
            clusters.append(
                dict(
                    bodies=r["bodies"],
                    first_possible_tt=(origin + timedelta(seconds=lo)).isoformat(
                        timespec="milliseconds"
                    ),
                    last_possible_tt=(origin + timedelta(seconds=hi)).isoformat(
                        timespec="milliseconds"
                    ),
                    duration_lower_seconds=guaranteed,
                    duration_upper_seconds=hi - lo,
                )
            )
    previous = max(
        (r for r in clusters if r["last_possible_tt"] < "1500"), key=lambda r: r["last_possible_tt"]
    )
    following = min(
        (r for r in clusters if r["first_possible_tt"] > "1500"),
        key=lambda r: r["first_possible_tt"],
    )
    return dict(
        model=model,
        orb=orb,
        clusters=len(clusters),
        uncertain_only=int(sum(r["duration_lower_seconds"] == 0 for r in clusters)),
        prior=previous,
        following=following,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", choices=["jpl", "moshier"], default="moshier")
    p.add_argument("--kernels", type=Path, default=Path("."))
    p.add_argument("--orbs", type=float, nargs="+", default=[5.99, 6.01])
    a = p.parse_args()
    if any(w < 5.95 or w > 6.05 for w in a.orbs):
        p.error("This local sensitivity experiment covers 5.95° through 6.05°.")
    print(
        json.dumps(
            dict(
                midpoint_conventions=convention_check(),
                sensitivity=[scan(675, 2050, w, a.model, a.kernels) for w in a.orbs],
            ),
            indent=2,
        )
    )
