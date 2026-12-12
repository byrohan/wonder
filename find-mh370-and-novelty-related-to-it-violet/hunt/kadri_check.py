"""Does the weak Cape Leeuwin signal of 00:54:30 UTC (Kadri 2024, bearing 306.18 deg) show at Perth Canyon?

The public IMOS logger 3376 was recording 00:50:18-00:55:25 UTC.  A distant source on that bearing reaches
Perth Canyon about a minute and a half before Cape Leeuwin, i.e. inside that recording.
Output: results/kadri_check.json   (uses ../imos.py and its cached recordings)
"""
import datetime as dt
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import imos  # noqa: E402

HA01 = (-34.8929, 114.1539)
T_HA01 = dt.datetime(2014, 3, 8, 0, 54, 30)
BEARING = 306.18


def lead_s(logger, bearing, c=1.485):
    la, lo = imos.LOGGERS[logger][3], imos.LOGGERS[logger][4]
    dn = (la - HA01[0]) * 111.2
    de = (lo - HA01[1]) * 111.2 * math.cos(math.radians((la + HA01[0]) / 2))
    b = math.radians(bearing)
    return (dn * math.cos(b) + de * math.sin(b)) / c


def main():
    out = {}
    for lg in ("PC3376", "PC3315"):
        for brg in (BEARING - 3, BEARING, BEARING + 3):
            off = lead_s(lg, brg)
            t_pc = T_HA01 - dt.timedelta(seconds=off)
            for t0, rec in imos.recordings(lg):
                n = len(rec["5-15Hz"])
                if not (t0 <= t_pc <= t0 + dt.timedelta(seconds=n)):
                    continue
                k = int((t_pc - t0).total_seconds())
                for b in ("5-15Hz", "15-60Hz"):
                    z = rec[b]
                    r = {"record": f"{t0.time()}-{(t0 + dt.timedelta(seconds=n)).time()}", "expected": str(t_pc.time()),
                         "z_at_expected": float(z[k]), "max_z_pm30s": float(np.nanmax(z[max(0, k - 30):k + 31])),
                         "max_z_pm90s": float(np.nanmax(z[max(0, k - 90):k + 91])), "record_max_z": float(np.nanmax(z)),
                         "record_max_at_s": int(np.nanargmax(z)), "noise_scale_dB": rec[b + "_mad_dB"]}
                    out[f"{lg} bearing {brg:.2f} {b}"] = r
                    if brg == BEARING:
                        print(f"{lg} {b}: lead {off:.0f} s, expected {t_pc.time()} in record {r['record']}: z {r['z_at_expected']:.1f}, "
                              f"max +-30 s {r['max_z_pm30s']:.1f}, max +-90 s {r['max_z_pm90s']:.1f}, record max {r['record_max_z']:.1f}")
        if not any(k.startswith(lg) for k in out):
            print(lg, "was not recording at the expected time")
    (HERE / "results" / "kadri_check.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
