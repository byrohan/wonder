"""Differential checks of the public image camera path with seeded, nonuniform RGBA."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def sample(tree, seed, count):
    sys.path.insert(0, str(tree.resolve()))
    import manim
    import numpy as np
    from PIL import Image

    if Path(manim.__file__).resolve().parent != tree.resolve() / "manim":
        raise RuntimeError("Wrong Manim import")
    rng = np.random.default_rng(seed)
    cases = {}
    for index in range(count):
        width, height = map(int, rng.integers(16, 107, size=2))
        cam = manim.Camera(pixel_width=width, pixel_height=height)
        bg = rng.integers(0, 256, (height, width, 4), dtype=np.uint8)
        source = rng.integers(0, 256, (*rng.integers(1, 31, size=2), 4), dtype=np.uint8)
        if index % 4 == 0:
            source[:, :, 3] = 255
        if index % 4 == 1:
            source[::2, :, 3] = 0
        cam.pixel_array[:] = bg
        obj = manim.ImageMobject(source)
        obj.set_resampling_algorithm(
            (
                Image.Resampling.NEAREST,
                Image.Resampling.BILINEAR,
                Image.Resampling.BICUBIC,
            )[index % 3]
        )
        # Mix affine and projective maps, clipping at all four edges. Occasionally
        # flatten the image to a line to exercise the degenerate-geometry path.
        obj.stretch_to_fit_width(rng.uniform(0.1, 50))
        obj.stretch_to_fit_height(rng.uniform(0.1, 42))
        obj.rotate(rng.uniform(-3.1, 3.1))
        obj.shift([rng.uniform(-15, 15), rng.uniform(-10, 10), 0])
        if index % 2:
            obj.points[:2, :2] += rng.uniform(-2.5, 2.5, (2, 2))
        if index % 19 == 0:
            obj.points[:, 1] = 0
        key = str(index)
        sequence = []
        for frame in range(3):
            if frame == 1:
                # Same projection over a changed background.
                cam.pixel_array[:] = bg[::-1]
            if frame == 2:
                # In-place source edit and subpixel geometry change.
                obj.pixel_array[:, ::2, 0] ^= 0xEF
                obj.shift([0.019, 0.007, 0])
            cam.display_image_mobject(obj, cam.pixel_array)
            sequence.append(hashlib.sha256(cam.pixel_array.tobytes()).hexdigest())
        cases[key] = sequence
    return cases


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seed", type=int, default=9372)
    p.add_argument("--cases", type=int, default=256)
    p.add_argument("--sample", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.cases <= 0:
        p.error("Expected at least one case")
    if args.sample:
        args.output.write_text(
            json.dumps(sample(args.candidate, args.seed, args.cases))
        )
        return
    if args.base.resolve() == args.candidate.resolve():
        p.error("Expected separate checkouts")
    evidence = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, tree in enumerate((args.base, args.candidate)):
            out = Path(tmp) / f"hashes-{i}.json"
            subprocess.run(
                [
                    sys.executable,
                    __file__,
                    args.base,
                    tree,
                    out,
                    "--seed",
                    str(args.seed),
                    "--cases",
                    str(args.cases),
                    "--sample",
                ],
                check=True,
                env=dict(os.environ, PYTHONHASHSEED="0"),
            )
            evidence.append(json.loads(out.read_text()))
    for key, base in evidence[0].items():
        if evidence[1][key] != base:
            raise ValueError(f"Case {key} differs with seed {args.seed}")
    report = {
        "cases": args.cases,
        "seed": args.seed,
        "frames": args.cases * 3,
        "sha256_of_frame_hashes": hashlib.sha256(
            json.dumps(evidence[0], separators=(",", ":")).encode()
        ).hexdigest(),
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(report)


if __name__ == "__main__":
    main()
