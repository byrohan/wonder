"""Rerun the dual-grid gap search with Uranus, Neptune and Pluto added."""

import argparse
from functools import partial
import json
import os
from pathlib import Path

from dual_bounds import one_year
from dual_events import search_year
from dual_gap_summary import study
from reproduce_gap import kernel
from sky import JplSky, TEN_NAMES, moshier


def assemble(a):
    kernels = a.kernels or a.work / "kernels"
    jobs = []
    if a.model in ("both", "jpl"):
        jobs.extend(
            [
                ("de441", 675, 1900, kernel(kernels, "de441_part-1.bsp", a.download)),
                ("de440s", 1900, 2050, kernel(kernels, "de440s.bsp", a.download)),
            ]
        )
    if a.model in ("both", "moshier"):
        jobs.append(("moshier", 675, 2050, None))
    events, bounds = a.work / "ten-events", a.work / "ten-bounds"
    for d in (events, bounds):
        d.mkdir(parents=True, exist_ok=True)
    for engine, first, stop, bsp in jobs:
        compute = (
            partial(moshier, outer=True)
            if bsp is None
            else JplSky(bsp, engine, outer=True).positions
        )
        for y in range(first, stop):
            for path, fn in (
                (events / f"{engine}-dual-{y:04d}.json", partial(search_year, y, compute)),
                (bounds / f"{engine}-bound0.02-{y:04d}.json", partial(one_year, y, compute, 0.02)),
            ):
                if path.exists():
                    continue
                result = fn(names=TEN_NAMES)
                temp = path.with_suffix(f".{os.getpid()}.tmp")
                temp.write_text(json.dumps(result, indent=2))
                temp.replace(path)
    engines = [True, False] if a.model == "both" else [a.model == "jpl"]
    return dict(bodies=TEN_NAMES, enclosures=[study(events, bounds, e) for e in engines])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--kernels", type=Path)
    p.add_argument("--model", choices=["jpl", "moshier", "both"], default="moshier")
    p.add_argument("--download", action="store_true")
    a = p.parse_args()
    print(json.dumps(assemble(a), indent=2))
