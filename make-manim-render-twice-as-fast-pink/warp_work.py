"""Count requested RGBA perspective samples in the unmodified zoom example."""

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch


def measure(base, tree):
    sys.path.insert(0, str(tree.resolve()))
    import manim
    from PIL import Image
    from bench import load_scenes, render

    if Path(manim.__file__).resolve().parent != tree.resolve() / "manim":
        raise RuntimeError("Wrong Manim import")
    scene = load_scenes(base.resolve())["MovingZoomedSceneAround"]
    original = Image.Image.transform
    requests = []

    def count(image, size, method, *args, **kwargs):
        # Pillow can call transform again after RGBA premultiplication.
        if image.mode == "RGBA" and method == Image.Transform.PERSPECTIVE:
            requests.append(tuple(map(int, size)))
        return original(image, size, method, *args, **kwargs)

    with patch.object(Image.Image, "transform", count):
        _, packets = render(scene, False, 854, 480, 15)
    return {
        "transform_calls": len(requests),
        "requested_output_pixels": sum(math.prod(s) for s in requests),
        "largest_output_pixels": max(math.prod(s) for s in requests),
        "request_digest": hashlib.sha256(json.dumps(requests).encode()).hexdigest(),
        "packet_digest": packets,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--one", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.one:
        args.output.write_text(json.dumps(measure(args.base, args.candidate)))
        return
    data = {}
    with tempfile.TemporaryDirectory() as directory:
        out = Path(directory) / "measurement.json"
        for name, tree in [("release", args.base), ("candidate", args.candidate)]:
            subprocess.run(
                [sys.executable, __file__, args.base, tree, out, "--one"], check=True
            )
            data[name] = json.loads(out.read_text())
    if data["release"]["packet_digest"] != data["candidate"]["packet_digest"]:
        raise ValueError("Encoded output changed")
    args.output.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
