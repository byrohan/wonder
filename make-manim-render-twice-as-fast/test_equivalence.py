"""Differential tests against the release algorithms, run with either tree first on PYTHONPATH."""

from __future__ import annotations

import itertools

import cairo
import numpy as np
import pytest

from manim import Camera, Circle, Dot, Mobject, Square, VGroup, VMobject


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int64])
@pytest.mark.parametrize("n", [1, 2, 10, 17])
def test_cubic_lengths(dtype, n):
    vm = VMobject()
    vm.points = (100 * np.random.default_rng(819).normal(size=(64, 3))).astype(dtype)
    for i in range(vm.get_num_curves()):
        f = vm.get_nth_curve_function(i)
        samples = np.array([f(t) for t in np.linspace(0, 1, n)])
        expected = np.linalg.norm(samples[1:] - samples[:-1], axis=1)
        np.testing.assert_array_equal(vm.get_nth_curve_length_pieces(i, n), expected)


def test_scalar_only_curve_override():
    class Special(VMobject):
        def get_nth_curve_function(self, n):
            def scalar(t):
                assert np.ndim(t) == 0
                return np.array([t, t, t])

            return scalar

    vm = Special()
    vm.points = np.zeros((4, 3))
    np.testing.assert_array_equal(vm.get_nth_curve_length_pieces(0, 2), [np.sqrt(3)])


def test_boundary_points_copies_and_updates():
    class CustomAnchors(Circle):
        def get_anchors(self):
            return [np.array([12.0, -2.0, 1.0])]

    for vm in (
        VMobject(),
        Dot(),
        Circle(),
        Square(),
        CustomAnchors(),
        VGroup(Circle(), Square()),
    ):
        for _ in range(2):
            expected = np.array(
                tuple(
                    itertools.chain.from_iterable(
                        sm.get_anchors() for sm in vm.get_family()
                    )
                )
            )
            actual = vm.get_points_defining_boundary()
            np.testing.assert_array_equal(actual, expected)
            assert not np.shares_memory(actual, vm.points)
            if len(expected):
                center = [
                    (expected[:, i].min() + expected[:, i].max()) / 2 for i in range(3)
                ]
                np.testing.assert_array_equal(vm.get_center(), center)
            vm.shift([1, 2, 3])


def test_center_respects_extremum_override():
    class Special(Mobject):
        def get_extremum_along_dim(self, points=None, dim=0, key=0):
            return 100 + dim

    m = Special()
    m.points = np.zeros((4, 3))
    np.testing.assert_array_equal(m.get_center(), [100, 101, 102])


def _context():
    ctx = cairo.Context(cairo.ImageSurface(cairo.FORMAT_ARGB32, 100, 100))
    ctx.translate(50, 50)
    ctx.scale(12.5, -12.5)
    return ctx


@pytest.mark.parametrize("count", [1, 4, 28, 32, 33, 120, 400])
@pytest.mark.parametrize("layout", ["native", "strided", "float32"])
def test_cairo_path_equals_scalar_reference(count, layout):
    rng = np.random.default_rng(5629)
    points = rng.normal(size=(count, 6))[:, ::2]
    if layout != "strided":
        points = points.astype(
            "float32" if layout == "float32" else "float64", order="C"
        )
    for i in range(4, count, 4):
        if i % 20:
            points[i, :2] = points[i - 1, :2]
    vm = VMobject()
    vm.points = points
    ref = _context()
    # Independently derive splits using adjacent pairs, not the vectorized method.
    boundaries = [0]
    for i in range(4, count, 4):
        if not vm.consider_points_equals_2d(points[i - 1], points[i]):
            boundaries.append(i)
    boundaries.append(count)
    for start, end in itertools.pairwise(boundaries):
        if end - start < 4:
            continue
        ref.new_sub_path()
        ref.move_to(*points[start, :2])
        for i in range(start, end - 3, 4):
            ref.curve_to(*points[i + 1 : i + 4, :2].ravel())
        if vm.consider_points_equals_2d(points[start], points[end - 1]):
            ref.close_path()
    actual = _context()
    Camera(pixel_width=100, pixel_height=100).set_cairo_context_path(actual, vm)
    assert list(actual.copy_path()) == list(ref.copy_path())
