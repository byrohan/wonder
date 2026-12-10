"""Compare complete camera buffers after deterministic, adversarial mutations."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def run(tree, cases, seed):
    sys.path.insert(0, str(tree.resolve()))
    import cairo
    import manim as m
    import numpy as np

    if Path(m.__file__).resolve() != tree.resolve() / "manim" / "__init__.py":
        raise ValueError("Camera imported from wrong checkout")
    rng = np.random.default_rng(seed)
    results = []
    for case in range(cases):
        w, h = [(427, 241), (640, 360), (854, 480), (1280, 720)][case % 4]
        camera = m.Camera(
            pixel_width=w,
            pixel_height=h,
            background_color="#523150",
            background_opacity=(case % 5) / 4,
        )
        context = camera.get_cairo_context(camera.pixel_array)
        if case % 17 == 8:
            context.set_dash([0.07, 0.14])
        if case % 13 == 5:
            context.rectangle(-3.2, -2.1, 6.6, 4.4)
            context.clip()
        if case % 19 == 3:
            context.set_operator(cairo.OPERATOR_SOURCE)
        if case % 23 == 9:
            context.set_antialias(cairo.ANTIALIAS_NONE)
        paths, objects = [], []
        # Interleave overlapping pairs so sorting by screen position would
        # give wrong pixels unless each connected group keeps its input order.
        for layer in range(2):
            for column in rng.permutation(6):
                x = (column - 2.5) * (2.22 if case % 5 else 0.83)
                n = int(rng.integers(180, 220))
                t = np.linspace(0, 2 * np.pi, n)
                p = np.column_stack(
                    (
                        x + 0.66 * np.cos((column + 1) * t + layer / 3),
                        np.sin(3 * t) + layer * 0.14,
                        np.zeros(n),
                    )
                )
                color = (m.BLUE, m.ORANGE, m.PINK, m.GREEN)[(column + layer) % 4]
                vm = m.VMobject(
                    stroke_width=float(rng.uniform(0.3, 4)),
                    stroke_color=color,
                    stroke_opacity=0.67,
                    fill_color=color,
                    fill_opacity=0.11,
                )
                vm.set_points_as_corners(p)
                vm.joint_type = (
                    m.LineJointType.ROUND,
                    m.LineJointType.BEVEL,
                    m.LineJointType.MITER,
                )[(case + column) % 3]
                if case % 7 == 0:
                    vm.set_stroke(m.YELLOW, width=5.25, opacity=0.41, background=True)
                if case % 9 == 0 and column == 0:
                    vm.set_fill([m.RED, m.YELLOW], opacity=0.33)
                if case % 11 == 2:
                    vm.points = np.asfortranarray(vm.points)
                if case % 13 == 1:
                    vm.points[64, 0] += 0.06
                paths.append(vm)
                objects.extend([vm, m.Dot([x, 0.29, 0], radius=0.17, color=color)])
        for step in range(6):
            if step == 1:
                for vm in paths:
                    vm.add_points_as_corners([vm.points[-1] + [0.04, 0.12, 0]])
            elif step == 2:
                for vm in paths[::2]:
                    vm.points[5, 0] += 0.09
                    vm.points[-1] = vm.points[0]
            elif step == 3:
                context.translate(float(rng.uniform(-0.4, 0.4)), 0.04)
                for vm in paths[::3]:
                    vm.points = vm.points[:-128]
            elif step == 4:
                objects.reverse()
                for vm in paths[1::2]:
                    vm.shift([0.096, -0.063, 0])
            elif step == 5:
                context.rotate(0.17)
                for vm in paths:
                    vm.points[4, 0] += 0.125
            camera.reset()
            camera.capture_mobjects(objects)
            context.get_target().flush()
            results.append(hashlib.sha256(camera.pixel_array).hexdigest())
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("fork", type=Path, nargs="?")
    p.add_argument("--cases", type=int, default=64)
    p.add_argument("--seed", type=int, default=7814)
    p.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.cases <= 0:
        p.error("cases must be positive")
    if args.worker:
        print(json.dumps(run(args.base, args.cases, args.seed)))
        return
    if args.fork is None or args.base.resolve() == args.fork.resolve():
        p.error("Choose distinct reference and candidate trees")

    def get(tree):
        return json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    Path(__file__).resolve(),
                    tree,
                    "--worker",
                    "--cases",
                    str(args.cases),
                    "--seed",
                    str(args.seed),
                ],
                env=dict(os.environ, PYTHONHASHSEED="0"),
                text=True,
            )
        )

    ref, candidate = get(args.base), get(args.fork)
    if len(ref) != args.cases * 6 or len(candidate) != len(ref):
        raise ValueError("Unexpected frame count")
    failed = [
        divmod(i, 6)
        for i, (a, b) in enumerate(zip(ref, candidate, strict=True))
        if a != b
    ]
    if failed:
        raise ValueError(
            f"{len(failed)} different buffers. First case and step: {failed[0]}"
        )
    print(
        json.dumps(
            {
                "seed": args.seed,
                "cases": args.cases,
                "matching_buffers": len(ref),
                "sha256_of_ordered_hex_digests": hashlib.sha256(
                    "".join(ref).encode()
                ).hexdigest(),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
