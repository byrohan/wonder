"""Search for 6° grand trines mixed in both the tropical and Lahiri sign grids."""

import argparse
from itertools import combinations
from datetime import datetime, timedelta
import json
import os
from pathlib import Path

import numpy as np

from census import errors_by_pairs, mixed_labels
from dual_zodiac import lahiri
from sky import JplSky, NAMES, moshier, noon_jd

W = 6.0
BODY_PAD_PER_HOUR = 2.0
GRID_PAD_PER_HOUR = 0.001


def may_cut(lo, hi, origin, pad):
    return np.floor((lo - origin - pad) / 30) != np.floor((hi - origin + pad) / 30)


def possible(lon, offsets, hours):
    body_pad = BODY_PAD_PER_HOUR * hours
    grid_pad = GRID_PAD_PER_HOUR * hours
    aligned = np.sort(lon, axis=1) - [0.0, 120.0, 240.0]
    lo, hi = aligned.min(axis=1), aligned.max(axis=1)
    return (
        (hi - lo <= W + 2 * body_pad)
        & may_cut(lo, hi, 0, body_pad)
        & may_cut(lo, hi, offsets, body_pad + grid_pad)
    )


def search_year(year, compute, names=NAMES):
    start = noon_jd(year) - 0.5
    origin = datetime(year, 1, 1)
    hours = np.arange(24 * (noon_jd(year + 1) - noon_jd(year)))
    offsets = lahiri(start + hours / 24)
    separation = np.abs((offsets + 15) % 30 - 15)
    valid = separation < W + GRID_PAD_PER_HOUR
    result = dict(year=year, possible_hours=int(valid.sum()), tested_triple_seconds=0, events=[])
    if not valid.any():
        return result
    hours, offsets = hours[valid], offsets[valid]
    hourly = compute(start + hours / 24)
    for ids in combinations(range(len(names)), 3):
        hs = hours[possible(hourly[:, ids], offsets, 1)]
        if not len(hs):
            continue
        minutes = (hs[:, None] * 60 + np.arange(60)).ravel()
        jd = start + minutes / 1440
        pts, shift = compute(jd)[:, ids], lahiri(jd)
        selected = minutes[possible(pts, shift, 1 / 60)]
        if not len(selected):
            continue
        pieces = []
        for i in range(0, len(selected), 256):
            sec = (selected[i : i + 256, None] * 60 + np.arange(60)).ravel()
            jd = start + sec / 86400
            lon, shift = compute(jd)[:, ids], lahiri(jd)
            hit = (
                (errors_by_pairs(lon) <= W)
                & mixed_labels(lon)
                & mixed_labels((lon - shift[:, None]) % 360)
            )
            pieces.append(sec[hit])
            result["tested_triple_seconds"] += len(sec)
        times = np.concatenate(pieces)
        if not len(times):
            continue
        begins = np.r_[0, np.flatnonzero(np.diff(times) != 1) + 1]
        for left, right in zip(begins, np.r_[begins[1:], len(times)]):
            first, last = int(times[left]), int(times[right - 1])
            mid = (first + last) // 2
            jd = np.array([start + mid / 86400])
            lon, shift = compute(jd)[:, ids][0], lahiri(jd)[0]

            def stamp(s):
                return (origin + timedelta(seconds=s)).isoformat()

            result["events"].append(
                dict(
                    bodies=[names[j] for j in ids],
                    first_tt=stamp(first),
                    last_tt=stamp(last),
                    seconds=last - first + 1,
                    midpoint_tt=stamp(mid),
                    tropical=lon.tolist(),
                    lahiri=((lon - shift) % 360).tolist(),
                    ayanamsha=float(shift),
                    worst_side_degrees=float(errors_by_pairs(lon[None, :])[0]),
                )
            )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("first", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--engine", choices=["de441", "de440s", "moshier"], required=True)
    p.add_argument("--kernel")
    a = p.parse_args()
    folder = Path(a.output)
    folder.mkdir(parents=True, exist_ok=True)
    compute = moshier if a.engine == "moshier" else JplSky(a.kernel, engine=a.engine).positions
    for y in range(a.first, a.stop):
        path = folder / f"{a.engine}-dual-{y:04d}.json"
        if path.exists():
            continue
        data = search_year(y, compute)
        temp = path.with_suffix(f".{os.getpid()}.tmp")
        temp.write_text(json.dumps(data, indent=2))
        temp.replace(path)
        if y % 100 == 99:
            print(f"Finished through {y}", flush=True)
