"""Reproduce the 697–2012 gap with one command. All dates are in TT."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

from dual_gap_summary import study
from grid_separation import exact_checks, transitions

BASE = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/"


def kernel(folder, name, download):
    path = folder / name
    if path.is_file():
        return path
    if not download:
        raise FileNotFoundError(f"{path} is required for JPL. Supply --download or --kernels.")
    folder.mkdir(exist_ok=True, parents=True)
    temp = path.with_suffix(".part")
    subprocess.run(
        [
            "curl",
            "--fail",
            "--silent",
            "--show-error",
            "--location",
            "--retry",
            "2",
            BASE + name,
            "--output",
            str(temp),
        ],
        check=True,
    )
    temp.replace(path)
    return path


def run(work, model, kernels, download):
    code = Path(__file__).resolve().parent
    events, bounds = work / "events", work / "bounds"
    models = []
    if model in ("both", "jpl"):
        models.extend(
            [
                ("de441", 675, 1900, kernel(kernels, "de441_part-1.bsp", download)),
                ("de440s", 1900, 2050, kernel(kernels, "de440s.bsp", download)),
            ]
        )
    if model in ("both", "moshier"):
        models.append(("moshier", 675, 2050, None))
    for engine, first, stop, bsp in models:
        extra = ["--kernel", str(bsp)] if bsp else []
        for script, folder in [("dual_events.py", events), ("dual_bounds.py", bounds)]:
            subprocess.run(
                [
                    sys.executable,
                    str(code / script),
                    str(folder),
                    str(first),
                    str(stop),
                    "--engine",
                    engine,
                    *extra,
                ],
                check=True,
                stdout=sys.stderr,
            )
    engines = [True, False] if model == "both" else [model == "jpl"]
    return dict(
        exact_shape_offset_cases=exact_checks(),
        detected_cutoffs=transitions(),
        enclosures=[study(events, bounds, jpl) for jpl in engines],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path, help="Directory for restartable annual results")
    p.add_argument("--model", choices=["moshier", "jpl", "both"], default="moshier")
    p.add_argument("--kernels", type=Path, help="Directory containing or receiving JPL kernels")
    p.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing public kernels (about 1.69 GB for JPL)",
    )
    a = p.parse_args()
    print(json.dumps(run(a.work, a.model, a.kernels or a.work / "kernels", a.download), indent=2))
