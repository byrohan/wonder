"""Count visible pixels while a Cairo group is still pending, then after painting."""

import argparse
import json
import sys
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tree", type=Path)
    args = p.parse_args()
    tree = args.tree.resolve()
    sys.path.insert(0, str(tree))
    import manim
    import numpy as np

    if Path(manim.__file__).resolve().parent != tree / "manim":
        raise RuntimeError("Wrong Manim import")
    camera = manim.Camera(pixel_width=200, pixel_height=120)
    ctx = camera.get_cairo_context(camera.pixel_array)
    original = camera.pixel_array.copy()
    shapes = []
    for x in (-4, 0, 4):
        t = np.linspace(0, 8, 701)
        shape = manim.VMobject(stroke_color=manim.BLUE, stroke_width=2)
        shape.set_points_as_corners(
            np.column_stack((x + 0.6 * np.cos(2 * t), np.sin(t), 0 * t))
        )
        shapes.append(shape)

    def changed():
        return int(np.any(original != camera.pixel_array, axis=2).sum())

    ctx.push_group()
    camera.display_multiple_non_background_colored_vmobjects(shapes, camera.pixel_array)
    pending = changed()
    ctx.pop_group_to_source()
    ctx.paint()
    print(
        json.dumps({"changed_before_paint": pending, "changed_after_paint": changed()})
    )


if __name__ == "__main__":
    main()
