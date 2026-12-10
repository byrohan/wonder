"""Optional in-place accelerator. Build against the same Cairo as Pycairo."""
import shlex
import subprocess

import cairo
from setuptools import Extension, setup


def flags(option):
    return shlex.split(subprocess.check_output(["pkg-config",option,"cairo"],text=True))


setup(
    name="manim-cairo-path",
    version="0.1",
    ext_modules=[Extension("_cairo_path", ["_cairo_path.c"],
        include_dirs=[cairo.get_include(),subprocess.check_output(["pkg-config","--variable=includedir","cairo"],text=True).strip()+"/cairo"],
        extra_link_args=flags("--libs"))],
)
