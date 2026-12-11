"""Check specified public TT instants against the JPL Horizons observer API."""

import argparse
import csv
from datetime import datetime
import json
import subprocess
from urllib.parse import urlencode

from geometry import mixed_elements, worst_error

IDS = dict(Sun=10, Moon=301, Mercury=199, Venus=299, Mars=4, Jupiter=5, Saturn=6)


def jd_tt(t):
    midnight = t.replace(hour=0, minute=0, second=0, microsecond=0)
    return t.toordinal() + 1721424.5 + (t - midnight).total_seconds() / 86400


def fetch(body, jds):
    query = dict(
        format="json",
        COMMAND=str(IDS[body]),
        CENTER="'500@399'",
        EPHEM_TYPE="OBSERVER",
        OBJ_DATA="NO",
        MAKE_EPHEM="YES",
        TIME_TYPE="TT",
        TLIST_TYPE="JD",
        TLIST=" ".join(f"'{jd:.10f}'" for jd in jds),
        QUANTITIES="'31'",
        CSV_FORMAT="YES",
        EXTRA_PREC="YES",
        CAL_FORMAT="JD",
    )
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urlencode(query)
    reply = json.loads(subprocess.check_output(["curl", "-fsSL", "--max-time", "45", url]))
    result = reply.get("result", "")
    if "$$SOE" not in result or "$$EOE" not in result:
        raise ValueError(reply.get("error", result[:400]))
    before, data = result.split("$$SOE", 1)
    labels = next(line for line in reversed(before.splitlines()) if "ObsEcLon" in line)
    cols = [c.strip() for c in next(csv.reader([labels]))]
    index = cols.index("ObsEcLon")
    rows = list(csv.reader(data.split("$$EOE")[0].strip().splitlines()))
    if len(rows) != len(jds) or any(abs(float(r[0]) - jd) > 1e-7 for r, jd in zip(rows, jds)):
        raise ValueError("Unexpected times returned by Horizons.")
    return [float(r[index]) for r in rows]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bodies", nargs=3, choices=IDS, required=True)
    p.add_argument(
        "times", nargs="+", help="Ordered proleptic Gregorian dates in TT, YYYY-MM-DDThh:mm:ss"
    )
    a = p.parse_args()
    epochs = [jd_tt(datetime.fromisoformat(t)) for t in a.times]
    if len(set(a.bodies)) != 3 or epochs != sorted(set(epochs)):
        p.error("Use distinct bodies and increasing, distinct TT epochs.")
    values = [fetch(body, epochs) for body in a.bodies]
    out = []
    for t, pos in zip(a.times, zip(*values)):
        out.append(
            dict(
                tt=t,
                bodies=a.bodies,
                longitudes=pos,
                mixed=mixed_elements(pos),
                worst_side_degrees=worst_error(pos),
            )
        )
    print(json.dumps(out, indent=2))
