"""Measure all ten previously unused, explicitly still-image gallery examples."""

import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
import textwrap
import time
from unittest.mock import patch

from bench import HOLDOUT, REV, SCENES, SOURCES


def examples(base):
    source = base / "docs/source/examples.rst"
    if (
        hashlib.sha256(source.read_bytes()).hexdigest()
        != SOURCES["docs/source/examples.rst"]
    ):
        raise RuntimeError("Gallery source digest differs from v0.22.1")
    gallery = source.read_text()
    directives = re.finditer(
        r"(?m)^\.\. manim:: (\w+)\n((?:[ \t]+:[^\n]+\n)*)", gallery
    )
    scenes = {}
    for match in directives:
        name, options = match.groups()
        if ":save_last_frame:" not in options or name in SCENES + HOLDOUT:
            continue
        start = re.search(rf"(?m)^ +class {name}\(", gallery).start()
        block = re.split(r"\n(?=\S)", gallery[start:], maxsplit=1)[0]
        scope = {"__name__": "still_gallery"}
        exec(
            compile(
                "from manim import *\n" + textwrap.dedent(block), str(source), "exec"
            ),
            scope,
        )
        scenes[name] = scope[name]
    if len(scenes) != 10:
        raise ValueError(f"Expected ten unseen gallery stills, got {len(scenes)}")
    return scenes


def worker(base, tree, verify):
    sys.path.insert(0, str(tree.resolve()))
    import manim
    from manim.scene.scene_file_writer import SceneFileWriter
    from PIL import Image

    if Path(manim.__file__).resolve().parent != tree.resolve() / "manim":
        raise RuntimeError("Wrong Manim import")
    records = {}
    for name, cls in examples(base).items():
        original = SceneFileWriter.save_image
        raw = []

        def save(writer, pixels, *, captured=raw, save_image=original):
            if pixels.shape != (480, 854, 4) or pixels.dtype.name != "uint8":
                raise ValueError("Unexpected raw still format")
            captured.append(hashlib.sha256(pixels.tobytes()).hexdigest())
            return save_image(writer, pixels)

        hook = (
            patch.object(SceneFileWriter, "save_image", save)
            if verify
            else contextlib.nullcontext()
        )
        with (
            tempfile.TemporaryDirectory() as media,
            hook,
            manim.tempconfig(
                {
                    "format": "png",
                    "save_last_frame": True,
                    "renderer": "cairo",
                    "media_dir": media,
                    "pixel_width": 854,
                    "pixel_height": 480,
                    "frame_rate": 15,
                    "seed": 0,
                    "disable_caching": True,
                    "preview": False,
                    "verbosity": "ERROR",
                    "progress_bar": "none",
                    "output_file": name,
                }
            ),
        ):
            start = time.perf_counter()
            scene = cls()
            scene.render()
            seconds = time.perf_counter() - start
            with Image.open(scene.renderer.file_writer.image_file_path) as image:
                if image.size != (854, 480) or image.mode != "RGBA":
                    raise ValueError("Unexpected PNG")
                digest = hashlib.sha256(image.tobytes()).hexdigest()
            if verify and raw != [digest]:
                raise ValueError(f"{name}: raw and decoded PNG differ")
            records[name] = {"rgba": digest, "seconds": seconds}
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--rounds", type=int, default=3)
    p.add_argument("--worker", choices=("verify", "time"), help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        args.output.write_text(
            json.dumps(
                worker(args.base.resolve(), args.candidate, args.worker == "verify")
            )
        )
        return
    if args.rounds < 1 or args.base.resolve() == args.candidate.resolve():
        p.error("Use positive rounds and distinct trees")
    rev = subprocess.check_output(
        ["git", "-C", args.base, "rev-parse", "HEAD"], text=True
    ).strip()
    if (
        rev != REV
        or subprocess.run(
            ["git", "-C", args.base, "diff", "--quiet", "HEAD", "--", "manim"]
        ).returncode
    ):
        p.error("Use a clean release baseline")
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    checks = {}
    times = {"release": [], "candidate": []}
    trees = {"release": args.base, "candidate": args.candidate}
    with tempfile.TemporaryDirectory() as directory:
        out = Path(directory) / "trial.json"
        for i in range(-1, args.rounds):
            for key in list(trees)[:: (-1 if i >= 0 and i % 2 else 1)]:
                mode = "verify" if i < 0 else "time"
                subprocess.run(
                    [
                        sys.executable,
                        __file__,
                        args.base,
                        trees[key],
                        out,
                        "--worker",
                        mode,
                    ],
                    check=True,
                    env=env,
                )
                rows = json.loads(out.read_text())
                hashes = {name: row["rgba"] for name, row in rows.items()}
                if checks and checks != hashes:
                    raise ValueError(f"Gallery images differ for {key}, {mode}")
                checks = hashes
                if i >= 0:
                    times[key].append(
                        {name: row["seconds"] for name, row in rows.items()}
                    )
                print(mode, i + 1, key, len(rows), flush=True)
            if i >= 0:
                totals = {
                    key: [sum(run.values()) for run in runs]
                    for key, runs in times.items()
                }
                report = {
                    "rgba": checks,
                    "size": [854, 480],
                    "per_scene_s": times,
                    "total_s": totals,
                    "complete_pairs": i + 1,
                    "planned_pairs": args.rounds,
                    "speedup": statistics.median(totals["release"])
                    / statistics.median(totals["candidate"]),
                }
                args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Median speedup {report['speedup']:.3f}x")


if __name__ == "__main__":
    main()
