"""Relative tracks in a flat east/north nautical-mile frame centred on Howland.

Clock origin: ship midnight starting July 2, 1937 = July 2 11:30 Greenwich.
No turn radius model. Positions outside the ship's log are scenarios.
"""
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
ORIGIN = (0.8, -176 - 37 / 60)  # rough island centre, degrees N, E
START = 10 + 40/60
STOP = 24 + 19 + 10/60


def rows(name):
    with (ROOT / name).open() as f:
        for row in csv.DictReader(f):
            hr, minute = divmod(int(row["ship"]), 100)
            row["t"] = (int(row["day"]) - 2) * 24 + hr + minute/60
            yield row


def unit(course):
    a = np.radians(course)
    return np.stack([np.sin(a), np.cos(a)], axis=-1)


def interp(track, t):
    """First column is time. Return only the two spatial components."""
    return np.stack([np.interp(t, track[:, 0], q) for q in track[:, 1:].T], axis=-1)


def chart():
    data = list(rows("chart.csv"))
    xy = np.array([(int(d["u"]) - 497, 820 - int(d["v"])) for d in data])
    c, s = np.cos(0.006), np.sin(0.006)
    local = xy @ np.array([[c, -s], [s, c]]) * [60/403, 60/405.33]
    return np.column_stack(([d["t"] for d in data], local))


# Speed proxy (kt) for the interval ending at each whole hour, from the "nautical
# miles" column on deck pp.6 and 10. See notes in README for partial hours.
SPEED = np.array([
    14.6, 14.6, 16.0, 15.0, *([14.6]*8), 12.9, 11.6,  # to ship midnight
    *([11.5]*5), 12.0, 12.5, 12.5, 12.5, 15.5, 15.5, 15.5,
    *([16.6]*4), *([17.4]*4),
])
assert len(SPEED) == 34


def dead_reckon():
    """Integrate gyro courses and log speeds without variation or set corrections."""
    data = list(rows("helm.csv"))
    turns = np.array([d["t"] for d in data])
    heading = np.array([float(d["course"] or 0) for d in data])
    t = np.union1d(turns, np.arange(11, 44))
    m = (t[:-1]+t[1:])/2
    courses = heading[np.searchsorted(turns, m) - 1]
    speed = SPEED[m.astype(int) - 10].copy()
    speed[(m > 32.1) & (m < 33.5)] = 0
    speed[(m > 33.5) & (m < 33 + 35/60)] = 12.5
    steps = unit(courses) * (speed * np.diff(t))[:, None]
    return np.column_stack((t, np.vstack(([0., 0.], steps.cumsum(axis=0)))))


def anchors(noon3=28):
    # Deck pp.6 and 10 converted by 60 NM/degree relative to 00:48 N, 176:37 W.
    # Start/stop points near shore are assumptions. The 0935 abeam fix is from p.11.
    return np.array([
        [START, -1, 0], [12, -9, 18], [20, 57, 68],
        [32.1, -1, 0], [33.5, -1, 0], [33+35/60, -.5, .5],
        [36, -2, 12+noon3], [44, -36, 77.5],
    ])


def track_fit(noon3=28, calibration="all"):
    dr = dead_reckon()
    # Last fix follows the cutoff. Extend to 2000 to use that endpoint in fitting.
    last = np.r_[44, dr[-1, 1:] + (44-STOP)*17.4*unit(244)]
    full = np.vstack((dr, last))
    fixes = anchors(noon3)
    if calibration == "shore":
        fixes = fixes[[0, 3, 4, 5]]
    elif calibration == "evening":
        fixes = fixes[[0, 2, 3, 4, 5, 7]]
    elif calibration != "all":
        raise ValueError(calibration)
    errors = np.column_stack((fixes[:, 0], fixes[:, 1:] - interp(full, fixes[:, 0])))
    return np.column_stack((dr[:, 0], dr[:, 1:] + interp(errors, dr[:, 0])))


def models():
    return {"chart": chart(), "log28": track_fit(), "log20": track_fit(20),
            "evening": track_fit(calibration="evening"),
            "shore": track_fit(calibration="shore")}


def to_clock(t):
    h, m = divmod(round(t*60), 60)
    return f"{2+h//24} {h%24:02d}:{m:02d}"


if __name__ == "__main__":
    print("Ship time, raw displacement, chart, adjusted log (NM east,north)")
    for t in chart()[:, 0]:
        print(to_clock(t), *(np.round(interp(tr, t), 1) for tr in
                            (dead_reckon(), chart(), track_fit())))
