"""Satellite-ping model for MH370: Inmarsat-3F1 ephemeris, BTO (timing) and BFO (frequency).

Everything here comes from two public documents:
  * ATSB, "MH370 - Definition of Underwater Search Areas" (18 Aug 2014), Appendix G:
    Table 1 (BTO calibration geometry), Table 3 (satellite location and velocity, ECEF),
    Table 4 (delta f_sat + delta f_AFC) and the BTO bias of -495,679 microseconds.
  * the Inmarsat signalling-unit log released by Malaysia (CSV copy in data/docs/inmarsat.csv).

Run `python sat.py` to print the self-checks (gate calibration, last ACARS position, 7th arc).
"""
import csv
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C_KM_S = 299792.458
F_UP = 1646.6525e6      # Hz, aircraft -> satellite (L band)
F_DOWN = 3615.1525e6    # Hz, satellite -> Perth (C band)
BTO_BIAS_US = -495679.0
GES = np.array([-2368.8, 4881.1, -3342.0])            # Perth ground station, ECEF km (ATSB Table 1)
A_WGS, F_WGS = 6378.137, 1 / 298.257223563
E2 = F_WGS * (2 - F_WGS)
SAT_NOMINAL = np.array([42164.2 * math.cos(math.radians(64.5)), 42164.2 * math.sin(math.radians(64.5)), 0.0])


def hms(s):
    """'HH:MM:SS' on 7 March, or after midnight on 8 March -> seconds after 2014-03-07 00:00 UTC."""
    h, m, sec = (float(x) for x in s.split(":"))
    t = h * 3600 + m * 60 + sec
    return t + 86400 if h < 12 else t


# ATSB Table 1 (positions only) and Table 3 (positions and velocities), km and km/s, ECEF.
_T1 = [("16:00:00", 18118.9, 38081.8, 706.7), ("16:05:00", 18119.6, 38081.5, 727.9),
       ("16:10:00", 18120.3, 38081.2, 748.7), ("16:15:00", 18120.9, 38080.9, 769.2),
       ("16:20:00", 18121.6, 38080.6, 789.4), ("16:25:00", 18122.2, 38080.3, 809.1)]
_T3 = [("16:30:00", 18122.9, 38080.0, 828.5, 0.00216, -0.00107, 0.06390),
       ("16:45:00", 18124.8, 38079.0, 884.2, 0.00212, -0.00114, 0.05980),
       ("16:55:00", 18126.1, 38078.3, 919.2, 0.00209, -0.00118, 0.05693),
       ("17:05:00", 18127.3, 38077.6, 952.5, 0.00206, -0.00120, 0.05395),
       ("18:25:00", 18136.7, 38071.8, 1148.5, 0.00188, -0.00117, 0.02690),
       ("19:40:00", 18145.1, 38067.0, 1206.3, 0.00189, -0.00092, -0.00148),
       ("20:40:00", 18152.1, 38064.0, 1159.7, 0.00200, -0.00077, -0.02422),
       ("21:40:00", 18159.5, 38061.3, 1033.8, 0.00212, -0.00076, -0.04531),
       ("22:40:00", 18167.2, 38058.3, 837.2, 0.00211, -0.00096, -0.06331),
       ("00:10:00", 18177.5, 38051.7, 440.0, 0.00160, -0.00151, -0.08188),
       ("00:20:00", 18178.4, 38050.8, 390.5, 0.00150, -0.00158, -0.08321)]
_T3_T = np.array([hms(r[0]) for r in _T3])
_T3_P = np.array([r[1:4] for r in _T3])
_T3_V = np.array([r[4:7] for r in _T3])
# ATSB Table 4: (delta f_sat + delta f_AFC), Hz
_T4 = [("16:30:00", 29.1), ("16:42:00", 27.6), ("16:55:00", 25.8), ("17:07:00", 24.1), ("18:25:00", 10.7),
       ("19:41:00", -0.5), ("20:41:00", -1.5), ("21:41:00", -18.0), ("22:41:00", -28.5),
       ("00:11:00", -37.7), ("00:19:00", -37.8)]
_T4_T = np.array([hms(r[0]) for r in _T4])
_T4_F = np.array([r[1] for r in _T4])


def sat_state(t):
    """Satellite ECEF position (km) and velocity (km/s) at t seconds after 2014-03-07 00:00 UTC.
    Cubic Hermite interpolation of ATSB Table 3; before 16:30 the Table 1 positions are used."""
    t = float(t)
    if t < _T3_T[0]:
        tt = np.array([hms(r[0]) for r in _T1] + [_T3_T[0]])
        pp = np.array([r[1:4] for r in _T1] + [list(_T3_P[0])])
        p = np.array([np.interp(t, tt, pp[:, k]) for k in range(3)])
        v = np.array([np.interp(t, tt, np.gradient(pp[:, k], tt)) for k in range(3)])
        return p, v
    i = int(np.clip(np.searchsorted(_T3_T, t) - 1, 0, len(_T3_T) - 2))
    h = _T3_T[i + 1] - _T3_T[i]
    s = (t - _T3_T[i]) / h
    h00, h10, h01, h11 = 2 * s**3 - 3 * s**2 + 1, s**3 - 2 * s**2 + s, -2 * s**3 + 3 * s**2, s**3 - s**2
    p = h00 * _T3_P[i] + h10 * h * _T3_V[i] + h01 * _T3_P[i + 1] + h11 * h * _T3_V[i + 1]
    d00, d10, d01, d11 = (6 * s**2 - 6 * s) / h, 3 * s**2 - 4 * s + 1, (-6 * s**2 + 6 * s) / h, 3 * s**2 - 2 * s
    v = d00 * _T3_P[i] + d10 * _T3_V[i] + d01 * _T3_P[i + 1] + d11 * _T3_V[i + 1]
    return p, v


def sat_afc(t):
    return float(np.interp(t, _T4_T, _T4_F))


def ecef(lat, lon, alt_km=0.0):
    la, lo = math.radians(lat), math.radians(lon)
    n = A_WGS / math.sqrt(1 - E2 * math.sin(la) ** 2)
    return np.array([(n + alt_km) * math.cos(la) * math.cos(lo), (n + alt_km) * math.cos(la) * math.sin(lo),
                     (n * (1 - E2) + alt_km) * math.sin(la)])


def enu_to_ecef(lat, lon, e, n, u):
    la, lo = math.radians(lat), math.radians(lon)
    sl, cl, so, co = math.sin(la), math.cos(la), math.sin(lo), math.cos(lo)
    return np.array([-so * e - sl * co * n + cl * co * u, co * e - sl * so * n + cl * so * u, cl * n + sl * u])


def bto(t, lat, lon, alt_km=0.0):
    """Predicted burst timing offset (microseconds)."""
    ps, _ = sat_state(t)
    r = np.linalg.norm(ps - ecef(lat, lon, alt_km)) + np.linalg.norm(ps - GES)
    return 2 * r / C_KM_S * 1e6 + BTO_BIAS_US


def bfo(t, lat, lon, alt_km, gs_kt, track_deg, roc_fpm=0.0, bias=0.0):
    """Predicted burst frequency offset (Hz), following Ashton et al. (2014) equation 2."""
    ps, vs = sat_state(t)
    pa = ecef(lat, lon, alt_km)
    gs = gs_kt * 1.852 / 3600.0
    tr = math.radians(track_deg)
    vh = enu_to_ecef(lat, lon, gs * math.sin(tr), gs * math.cos(tr), 0.0)
    va = vh + enu_to_ecef(lat, lon, 0.0, 0.0, roc_fpm * 0.3048 / 60.0 / 1000.0)
    u = (ps - pa) / np.linalg.norm(ps - pa)
    d_up = F_UP / C_KM_S * float(np.dot(va - vs, u))
    un = (SAT_NOMINAL - ecef(lat, lon, 0.0))
    un /= np.linalg.norm(un)
    d_comp = -F_UP / C_KM_S * float(np.dot(vh, un))
    ug = (GES - ps) / np.linalg.norm(GES - ps)
    d_down = F_DOWN / C_KM_S * float(np.dot(vs, ug))
    return d_up + d_comp + d_down + sat_afc(t) + bias


def arc_lon(t, bto_us, lat, alt_km=0.0, east=True):
    """Longitude on the ping ring for a given latitude (east or west of the satellite)."""
    lo, hi = (64.5, 64.5 + 80.0) if east else (64.5 - 80.0, 64.5)
    f = lambda x: bto(t, lat, x, alt_km) - bto_us
    a, b = f(lo), f(hi)
    if a * b > 0:
        return float("nan")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        m = f(mid)
        if (a < 0) == (m < 0):
            lo, a = mid, m
        else:
            hi = mid
    return 0.5 * (lo + hi)


# The handshakes used for path fitting: (label, time, BTO microseconds or None, BFO Hz or None)
PINGS = [("arc1", "18:28:14.904", 12480.0, 143.0), ("call1", "18:39:55", None, 88.0),
         ("arc2", "19:41:02.906", 11500.0, 111.0), ("arc3", "20:41:04.904", 11740.0, 141.0),
         ("arc4", "21:41:26.905", 12780.0, 168.0), ("arc5", "22:41:21.906", 14540.0, 204.0),
         ("call2", "23:14:30", None, 219.0), ("arc6", "00:10:59.928", 18040.0, 252.0),
         ("arc7", "00:19:29.416", 18400.0, 182.0)]


def read_log():
    rows = []
    with open(HERE / "data" / "docs" / "inmarsat.csv", newline="", encoding="utf-8", errors="ignore") as f:
        for r in csv.DictReader(f):
            d, tm = r["Time"].split(" ")
            day = int(d.split("/")[0])
            h, m, s = tm.split(":")
            t = (day - 7) * 86400 + int(h) * 3600 + int(m) * 60 + float(s)
            fo, bt = r["Frequency Offset (Hz)"], r["Burst Timing Offset (microseconds)"]
            rows.append({"t": t, "chan": r["Channel Name"], "type": r["Channel Type"], "su": r["SU Type"],
                         "bfo": float(fo) if fo else None, "bto": float(bt) if bt else None})
    return rows


def _fmt(t):
    t = int(round(t)) % 86400
    return f"{t//3600:02d}:{t%3600//60:02d}:{t%60:02d}"


if __name__ == "__main__":
    log = read_log()
    klia = (2.7456, 101.7100, 0.021)
    gate = [r for r in log if r["t"] < hms("16:30:00") and r["bto"] and "R1200" in r["chan"]]
    res = np.array([r["bto"] - bto(r["t"], *klia) for r in gate])
    print(f"gate BTO check: {len(gate)} R1200 bursts, observed-predicted mean {res.mean():+.1f} us, sd {res.std():.1f} us")
    g = [r for r in log if r["t"] < hms("16:30:00") and r["bfo"] is not None and r["type"] == "R-Channel RX"]
    for ch in sorted({r["chan"] for r in g}):
        d = np.array([r["bfo"] - bfo(r["t"], *klia, 0.0, 0.0) for r in g if r["chan"] == ch])
        print(f"gate BFO bias  {ch}: n={len(d)} mean {d.mean():.1f} Hz sd {d.std():.1f}")
    print("in-flight R-channel rows near the last ACARS report (17:06:43; 5.30N 102.82E, 471 kt, track 25, level):")
    for r in log:
        if hms("17:06:00") < r["t"] < hms("17:08:30") and r["bfo"] is not None and r["type"] == "R-Channel RX":
            p = bfo(r["t"], 5.30, 102.82, 10.7, 471.0, 25.0, 0.0)
            print(f"   {_fmt(r['t'])} BFO {r['bfo']:.0f} model-without-bias {p:.1f} -> bias {r['bfo']-p:.1f};"
                  f" BTO {r['bto']:.0f} model {bto(r['t'],5.30,102.82,10.7):.0f}")
    t7 = hms("00:19:29.416")
    print("7th arc (BTO 18400 us) longitude at sea level / 10.7 km altitude:")
    for la in (-20, -25, -30, -34.2342, -35.6, -38, -40):
        print(f"   lat {la:8.4f}: lon {arc_lon(t7, 18400, la, 0.0):.3f} / {arc_lon(t7, 18400, la, 10.7):.3f}")
