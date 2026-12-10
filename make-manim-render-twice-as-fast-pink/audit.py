"""Audit Cairo output at the renderer boundary and with FFmpeg's framehash muxer."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch


def record(tree, scenes_dir, group, width, height, fps):
    sys.path.insert(0, str(tree.resolve()))
    import manim
    from manim.renderer.cairo_renderer import CairoRenderer

    if Path(manim.__file__).resolve().parent != tree.resolve() / "manim":
        raise RuntimeError("Wrong Manim import")
    # Use the published, checksum-verified scene definitions.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from bench import HOLDOUT, SCENES, load_scenes

    classes = load_scenes(scenes_dir.resolve())
    names = {
        "primary": SCENES,
        "holdout": HOLDOUT,
        "zoom": ["MovingZoomedSceneAround"],
    }[group]
    original = CairoRenderer.add_frame
    evidence = {}
    for name in names:
        hashes = []

        def capture(renderer, frame, num_frames=1, *, collected=hashes):
            if not renderer.skip_animations:
                if frame.shape != (height, width, 4) or frame.dtype.name != "uint8":
                    raise ValueError("Unexpected raw frame format")
                collected.extend(
                    [hashlib.sha256(frame.tobytes()).digest()] * num_frames
                )
            return original(renderer, frame, num_frames)

        with (
            tempfile.TemporaryDirectory() as media,
            manim.tempconfig(
                {
                    "renderer": "cairo",
                    "media_dir": media,
                    "pixel_width": width,
                    "pixel_height": height,
                    "frame_rate": fps,
                    "disable_caching": True,
                    "format": "mp4",
                    "verbosity": "ERROR",
                    "progress_bar": "none",
                    "seed": 0,
                    "output_file": name,
                    "preview": False,
                }
            ),
            patch.object(CairoRenderer, "add_frame", capture),
        ):
            scene = classes[name]()
            scene.render()
            movie = scene.renderer.file_writer.movie_file_path
            records = subprocess.check_output(
                [
                    "ffmpeg",
                    "-v",
                    "error",
                    "-nostdin",
                    "-i",
                    str(movie),
                    "-map",
                    "0:v:0",
                    "-pix_fmt",
                    "rgb24",
                    "-c:v",
                    "rawvideo",
                    "-fps_mode",
                    "passthrough",
                    "-enc_time_base",
                    "demux",
                    "-f",
                    "framehash",
                    "-hash",
                    "sha256",
                    "-",
                ],
                text=True,
            ).splitlines()
            rows = [line for line in records if line and not line.startswith("#")]
            if not rows or len(rows) != len(hashes):
                raise ValueError(
                    f"{name}: {len(rows)} decoded vs {len(hashes)} raw frames"
                )
            counts = [int(row.split(",")[4]) for row in rows]
            if set(counts) != {width * height * 3}:
                raise ValueError("Unexpected FFmpeg decoded size")
            evidence[name] = {
                "frames": len(hashes),
                "rgba": hashlib.sha256(b"".join(hashes)).hexdigest(),
                "decoded_rgb_and_timing": hashlib.sha256(
                    "\n".join(records).encode()
                ).hexdigest(),
                "time_base": next(row for row in records if row.startswith("#tb ")),
                "first_record": rows[0],
                "last_record": rows[-1],
            }
            print(name, len(rows), flush=True)
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("other", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--group", choices=["primary", "holdout", "zoom"], default="primary"
    )
    parser.add_argument("--size", nargs=3, type=int, default=[854, 480, 15])
    parser.add_argument("--record", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.record:
        args.output.write_text(
            json.dumps(record(args.other, args.base, args.group, *args.size), indent=2)
            + "\n"
        )
        return
    if args.base.resolve() == args.other.resolve():
        parser.error("Expected two distinct trees")
    with tempfile.TemporaryDirectory() as directory:
        reports = []
        for i, tree in enumerate((args.base, args.other)):
            out = Path(directory) / f"{i}.json"
            subprocess.run(
                [
                    sys.executable,
                    __file__,
                    args.base,
                    tree,
                    out,
                    "--record",
                    "--group",
                    args.group,
                    "--size",
                    *map(str, args.size),
                ],
                check=True,
                env=dict(
                    os.environ,
                    PYTHONHASHSEED="0",
                    OPENBLAS_NUM_THREADS="1",
                    OMP_NUM_THREADS="1",
                    VECLIB_MAXIMUM_THREADS="1",
                ),
            )
            reports.append(json.loads(out.read_text()))
        if reports[0] != reports[1]:
            differences = [
                name for name in reports[0] if reports[0][name] != reports[1].get(name)
            ]
            raise SystemExit(f"Frame audit differs for {differences}")
        report = {
            "group": args.group,
            "size": args.size,
            "scenes": reports[0],
            "ffmpeg": subprocess.check_output(
                ["ffmpeg", "-version"], text=True
            ).splitlines()[0],
            "frames": sum(scene["frames"] for scene in reports[0].values()),
        }
        args.output.write_text(json.dumps(report, indent=2) + "\n")
        print(f"{report['frames']} raw and decoded frames agree")


if __name__ == "__main__":
    main()
