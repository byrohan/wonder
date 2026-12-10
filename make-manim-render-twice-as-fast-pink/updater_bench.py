"""Time Mobject.update with common public updater forms, separately from rendering."""

import argparse
import json
import statistics
import subprocess
import sys
import tempfile
import time
from functools import partial, wraps
from pathlib import Path


def measure(tree, loops):
    sys.path.insert(0, str(tree.resolve()))
    import manim

    if Path(manim.__file__).resolve().parent != tree.resolve() / "manim":
        raise RuntimeError("Wrong Manim import")

    def simple(obj):
        return None

    def timed(obj, dt):
        return None

    class Listener:
        def update(self, obj, dt):
            return None

    @wraps(timed)
    def wrapped(*args):
        return timed(*args)

    functions = {
        "simple": simple,
        "timed": timed,
        "method": Listener().update,
        "partial": partial(timed),
        "wrapped": wrapped,
    }
    rows = {}
    for label, func in functions.items():
        obj = manim.Mobject().add_updater(func)
        for _ in range(128):
            obj.update(0.125)
        start = time.perf_counter_ns()
        for _ in range(loops):
            obj.update(0.125)
        rows[label] = (time.perf_counter_ns() - start) / loops
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--loops", type=int, default=30000)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--one", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.one:
        args.output.write_text(json.dumps(measure(args.candidate, args.loops)))
        return
    if min(args.rounds, args.loops) < 1:
        parser.error("Rounds and loops must be positive")
    reports = {"original": [], "candidate": []}
    trees = {"original": args.base, "candidate": args.candidate}
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "one.json"
        for idx in range(args.rounds):
            for key in list(trees)[:: (-1 if idx % 2 else 1)]:
                subprocess.run(
                    [
                        sys.executable,
                        __file__,
                        args.base,
                        trees[key],
                        out,
                        "--loops",
                        str(args.loops),
                        "--one",
                    ],
                    check=True,
                )
                reports[key].append(json.loads(out.read_text()))
    ratios = {
        k: statistics.median(r[k] for r in reports["original"])
        / statistics.median(r[k] for r in reports["candidate"])
        for k in reports["original"][0]
    }
    args.output.write_text(
        json.dumps(
            {
                "loops": args.loops,
                "units": "nanoseconds per Mobject.update",
                "runs": reports,
                "median_speedups": ratios,
            },
            indent=2,
        )
        + "\n"
    )
    print(ratios)


if __name__ == "__main__":
    main()
