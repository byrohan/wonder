"""Verify two-grid overlaps with a five-minute catalog and a separate candidate rule."""

import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path

import numpy as np

from catalog import STEP, record_path
from census import TRIPLES, errors_by_pairs, mixed_labels
from dual_zodiac import lahiri
from sky import JplSky, NAMES, moshier, noon_jd


def close_to_boundary(points, pad):
    residual = (points + 15) % 30 - 15
    return (np.abs(residual) <= pad).any(axis=1)


def run_check(a):
    compute = moshier if a.engine == "moshier" else JplSky(a.kernel, engine=a.engine).positions
    events = []
    seconds_checked = 0
    for year in range(a.first, a.stop):
        origin = datetime(year, 1, 1)
        jd0 = noon_jd(year) - 0.5
        # For nearby integer seconds to become mixed, a currently homogeneous
        # triple must either already be mixed or have a body close to a boundary.
        raw = np.load(record_path(a.catalog, a.engine, year), allow_pickle=False)
        rows = raw[errors_by_pairs(raw["lon"]) <= 7.0]
        ticks, inv = np.unique(rows["tick"], return_inverse=True)
        shift = lahiri(jd0 + ticks / (1440 // STEP))[inv]
        sid = (rows["lon"] - shift[:, None]) % 360
        mask = (
            (np.abs((shift + 15) % 30 - 15) < 6.001)
            & (mixed_labels(rows["lon"]) | close_to_boundary(rows["lon"], 0.5))
            & (mixed_labels(sid) | close_to_boundary(sid, 0.501))
        )
        rows = rows[mask]
        for k in np.unique(rows["triple"]):
            ids = TRIPLES[k]
            windows = np.sort(rows["tick"][rows["triple"] == k].astype(np.int64))
            kept = []
            for i in range(0, len(windows), 32):
                s = (windows[i : i + 32, None] * 300 + np.arange(300)).ravel()
                jd = jd0 + s / 86400
                lon = compute(jd)[:, ids]
                sid = (lon - lahiri(jd)[:, None]) % 360

                # Test element labels as literal sign residues and use cyclic
                # gaps for the aspect test, independently of the hour screen.
                def mixed(p):
                    z = (p // 30).astype(int) % 4
                    return z.min(axis=1) != z.max(axis=1)

                ordered = np.sort(lon, axis=1)
                gap = np.diff(ordered, axis=1, append=ordered[:, :1] + 360)
                hit = (np.max(np.abs(gap - 120), axis=1) <= 6) & mixed(lon) & mixed(sid)
                seconds_checked += len(s)
                kept.append(s[hit])
            times = np.concatenate(kept)
            if not len(times):
                continue
            begins = np.r_[0, np.flatnonzero(np.diff(times) != 1) + 1]
            for left, right in zip(begins, np.r_[begins[1:], len(times)]):

                def stamp(s):
                    return (origin + timedelta(seconds=int(s))).isoformat()

                events.append(
                    dict(
                        bodies=[NAMES[j] for j in ids],
                        first_tt=stamp(times[left]),
                        last_tt=stamp(times[right - 1]),
                        seconds=int(right - left),
                    )
                )
    return dict(
        first=a.first,
        stop_exclusive=a.stop,
        engine=a.engine,
        candidate_triple_seconds=seconds_checked,
        events=sorted(events, key=lambda row: row["first_tt"]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog", type=Path)
    p.add_argument("first", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--engine", choices=["de441", "de440s", "moshier"], required=True)
    p.add_argument("--kernel")
    a = p.parse_args()
    print(json.dumps(run_check(a), indent=2))
