"""Compare mixed-element grand trines in tropical and traditional Lahiri sign grids."""

import argparse
from datetime import datetime, timedelta
import json

import numpy as np
import swisseph as swe

from catalog import STEP, record_path
from census import TRIPLES, errors_by_pairs, mixed_labels
from sky import NAMES, noon_jd


def lahiri(jds):
    swe.set_sid_mode(swe.SIDM_LAHIRI)
    return np.fromiter(
        (swe.get_ayanamsa_ex(float(t), swe.FLG_MOSEPH)[1] for t in jds), float, len(jds)
    )


def joint_fraction(worst, separation):
    return np.maximum(worst - separation, 0) / 30


def iid_joint(orb, separation):
    r = np.minimum(separation / orb, 1)
    return orb / 45 * (1 - r) ** 2 * (1 + r / 2)


def classifications(catalog, year, engine, orb):
    raw = np.load(record_path(catalog, engine, year), allow_pickle=False)
    errors = errors_by_pairs(raw["lon"])
    ok = errors <= orb
    rows = raw[ok]
    times, inverse = np.unique(rows["tick"], return_inverse=True)
    when = noon_jd(year) - 0.5 + times / (1440 // STEP)
    offsets = lahiri(when)[inverse]
    d = np.abs((offsets + 15) % 30 - 15)
    tropical = mixed_labels(rows["lon"])
    sidereal = mixed_labels((rows["lon"] - offsets[:, None]) % 360)
    joint = tropical & sidereal
    if np.any(joint & (errors[ok] <= d)):
        raise AssertionError("Mixed in both although the boundary sets are too far apart.")
    return rows, errors[ok], d, tropical, sidereal


def year_result(catalog, year, engine, orb):
    rows, errors, d, tropical, sidereal = classifications(catalog, year, engine, orb)
    joint = tropical & sidereal
    hits = rows[joint]
    examples = []
    if len(hits):
        for index in (np.argmin(hits["tick"]), np.argmax(hits["tick"])):
            record = hits[index]
            tt = datetime(year, 1, 1) + timedelta(minutes=STEP * int(record["tick"]))
            examples.append(
                dict(
                    tt=tt.isoformat(),
                    bodies=[NAMES[k] for k in TRIPLES[record["triple"]]],
                    longitude=record["lon"].tolist(),
                )
            )
    return dict(
        year=year,
        qualifying=len(rows),
        tropical_mixed=int(tropical.sum()),
        lahiri_mixed=int(sidereal.sum()),
        both_mixed=int(joint.sum()),
        eligible_by_shape=int((errors > d).sum()),
        joint_rotation_expected_count=float(joint_fraction(errors, d).sum()),
        iid_shape_expected_count_at_these_times=float(iid_joint(orb, d).sum()),
        first_last=examples,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog")
    p.add_argument("first", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--orb", type=float, default=6)
    p.add_argument("--engine", choices=["de441", "de440s", "de441p2", "moshier"], required=True)
    a = p.parse_args()
    if not 0 < a.orb <= 8:
        p.error("Use an orb in (0,8] for this catalog.")
    rows = [year_result(a.catalog, y, a.engine, a.orb) for y in range(a.first, a.stop)]
    keys = (
        "qualifying",
        "tropical_mixed",
        "lahiri_mixed",
        "both_mixed",
        "eligible_by_shape",
        "joint_rotation_expected_count",
        "iid_shape_expected_count_at_these_times",
    )
    totals = {k: sum(r[k] for r in rows) for k in keys}
    nonempty = [r for r in rows if r["both_mixed"]]
    print(
        json.dumps(
            dict(
                first=a.first,
                stop_exclusive=a.stop,
                orb=a.orb,
                engine=a.engine,
                totals=totals,
                years_with_overlap=len(nonempty),
                earliest=nonempty[0]["first_last"][0] if nonempty else None,
                latest=nonempty[-1]["first_last"][-1] if nonempty else None,
                by_year=rows,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
