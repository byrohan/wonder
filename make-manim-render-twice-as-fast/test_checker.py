"""Negative controls: a changed image, timestamp, count or run must fail closed."""

from copy import deepcopy

import pytest
from compare import compare, verify


def sample():
    return {
        "mode": "verify",
        "versions": {"python": "3.13"},
        "size": [854, 480, 15],
        "scenes": {
            "sample": {
                "raw": ["A", "A", "B"],
                "decoded": [["0", "a"], ["1/15", "a"], ["2/15", "b"]],
                "timing": ["15", "1/5"],
            }
        },
    }


def test_identical_repeats_and_independent_records():
    ref = sample()
    assert verify(ref, deepcopy(ref))["sample"]["frames"] == 3


@pytest.mark.parametrize(
    "channel,index,replacement",
    [
        ("raw", 1, "changed"),
        ("decoded", 2, ["2/15", "changed"]),
        ("decoded", 2, ["3/15", "b"]),
        ("timing", 1, "2/5"),
    ],
)
def test_one_bad_frame_or_timestamp(channel, index, replacement):
    ref = sample()
    other = deepcopy(ref)
    other["scenes"]["sample"][channel][index] = replacement
    with pytest.raises(ValueError, match="mismatch"):
        verify(ref, other)


@pytest.mark.parametrize("channel", ["raw", "decoded"])
def test_dropped_repeat(channel):
    ref = sample()
    other = deepcopy(ref)
    del other["scenes"]["sample"][channel][1]
    with pytest.raises(ValueError, match="length mismatch"):
        verify(ref, other)


def test_wrong_dimensions_or_dependencies():
    ref = sample()
    for key in ("size", "versions"):
        other = deepcopy(ref)
        other[key] = None
        with pytest.raises(ValueError, match="differs"):
            verify(ref, other)


def test_invalid_or_inconsistent_timing():
    checks = verify(sample(), sample())
    record = {**sample(), "mode": "seconds", "scenes": {"sample": 4.0}, "total": 4.0}
    for wrong in [
        dict(record, total=2.0),
        dict(record, scenes={"sample": -4.0}, total=-4.0),
    ]:
        with pytest.raises(ValueError, match="Invalid timer"):
            compare([record], [wrong], checks)


def test_score_is_ratio_of_median_totals():
    checks = verify(sample(), sample())

    def record(t):
        return {**sample(), "mode": "seconds", "scenes": {"sample": t}, "total": t}

    base = list(map(record, [1.0, 9.0, 20.0]))
    candidate = list(map(record, [0.1, 4.0, 3.0]))
    assert compare(base, candidate, checks)["speedup"] == 3.0
