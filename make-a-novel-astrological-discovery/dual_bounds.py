"""Bound continuous dual-grid events by adaptive subdivision under explicit speed limits."""

import argparse
from itertools import combinations
import json
import os
from pathlib import Path

import numpy as np

from dual_events import BODY_PAD_PER_HOUR, GRID_PAD_PER_HOUR, W, may_cut
from dual_zodiac import lahiri
from sky import JplSky, NAMES, moshier, noon_jd

EPS = 1e-7  # degree padding for floating-point decisions


def classify(lon, offsets, width, orb=W):
    """Possible anywhere in the interval, and guaranteed throughout it."""
    p = BODY_PAD_PER_HOUR * width / 7200 + EPS
    q = GRID_PAD_PER_HOUR * width / 7200 + EPS
    aligned = np.sort(lon, axis=1) - [0.0, 120.0, 240.0]
    lo, hi = aligned.min(axis=1), aligned.max(axis=1)
    spread = hi - lo
    d = np.abs((offsets + 15) % 30 - 15)
    possible = (
        (spread <= orb + 2 * p)
        & (d <= orb + q)
        & may_cut(lo, hi, 0, p)
        & may_cut(lo, hi, offsets, p + q)
    )
    certain = (
        (spread < orb - 2 * p)
        & (spread > 2 * (p + q))
        & may_cut(lo, hi, 0, -p)
        & may_cut(lo, hi, offsets, -(p + q))
    )
    if np.any(certain & ~possible):
        raise AssertionError("Interval classifications are inconsistent.")
    return possible, certain


def merge(intervals):
    merged = []
    for left, right in sorted(intervals):
        if merged and left == merged[-1][1]:
            merged[-1][1] = right
        else:
            merged.append([left, right])
    return merged


def enclose(ids, starts, lon, offsets, jd0, compute, resolution, orb=W):
    width = 3600.0
    certain_intervals, unresolved = [], []
    evaluated = 0
    while len(starts):
        possible, certain = classify(lon, offsets, width, orb)
        evaluated += len(starts)
        certain_intervals.extend(zip(starts[certain], starts[certain] + width))
        maybe = starts[possible & ~certain]
        if width <= resolution:
            unresolved.extend(zip(maybe, maybe + width))
            break
        width /= 2
        starts = np.concatenate([maybe, maybe + width])
        if len(starts):
            jd = jd0 + (starts + width / 2) / 86400
            lon, offsets = compute(jd)[:, ids], lahiri(jd)
    inner = merge(certain_intervals)
    outer = merge(certain_intervals + unresolved)
    clusters = []
    for left, right in outer:
        contained = [(a, b) for a, b in inner if left <= a and b <= right]
        clusters.append(dict(outer_seconds=[left, right], inner_seconds=contained))
    return clusters, evaluated


def one_year(year, compute, resolution, names=NAMES, orb=W):
    jd0 = noon_jd(year) - 0.5
    days = np.arange(noon_jd(year + 1) - noon_jd(year))
    day_shift = lahiri(jd0 + days + 0.5)
    d = np.abs((day_shift + 15) % 30 - 15)
    days = days[d <= orb + GRID_PAD_PER_HOUR * 12 + EPS]
    output = dict(year=year, allowed_days=len(days), evaluated_triple_intervals=0, clusters=[])
    if not len(days):
        return output
    hours = (days[:, None] * 24 + np.arange(24)).ravel()
    jd = jd0 + (hours + 0.5) / 24
    offsets = lahiri(jd)
    keep = np.abs((offsets + 15) % 30 - 15) <= orb + GRID_PAD_PER_HOUR * 0.5 + EPS
    hours, jd, offsets = hours[keep], jd[keep], offsets[keep]
    if not len(jd):
        return output
    lon = compute(jd)
    for ids in combinations(range(len(names)), 3):
        clusters, n = enclose(
            ids, hours.astype(float) * 3600, lon[:, ids], offsets, jd0, compute, resolution, orb
        )
        output["evaluated_triple_intervals"] += n
        for row in clusters:
            row["bodies"] = [names[b] for b in ids]
            output["clusters"].append(row)
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("first", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--engine", choices=["de441", "de440s", "moshier"], required=True)
    p.add_argument("--kernel")
    p.add_argument("--resolution", type=float, default=0.02, help="Stop width in seconds")
    a = p.parse_args()
    if not 0.001 <= a.resolution <= 1:
        p.error("Choose a resolution between 0.001 and 1 second.")
    compute = moshier if a.engine == "moshier" else JplSky(a.kernel, engine=a.engine).positions
    folder = Path(a.output)
    folder.mkdir(parents=True, exist_ok=True)
    for year in range(a.first, a.stop):
        target = folder / f"{a.engine}-bound{a.resolution:g}-{year:04d}.json"
        if target.exists():
            continue
        info = one_year(year, compute, a.resolution)
        temp = target.with_suffix(f".{os.getpid()}.tmp")
        temp.write_text(json.dumps(info, indent=2))
        temp.replace(target)
        if year % 100 == 99:
            print(f"Finished through {year}", flush=True)
