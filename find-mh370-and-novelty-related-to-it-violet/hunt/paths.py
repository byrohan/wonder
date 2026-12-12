"""Route simulations for MH370 between the 2nd arc (19:41 UTC) and the 7th arc (00:19 UTC).

For every start latitude on the 2nd arc, five autopilot lateral modes, several flight levels and two
speed schedules, the initial track and Mach number are fitted so that the simulated aircraft (flying
through ERA5 winds and temperatures) crosses the later ping rings at the recorded times.  The output is
a table of best-fitting routes with their timing (BTO) and frequency (BFO) misfits and where each one
crosses the 7th arc.

    python paths.py            # all configurations -> results/paths.json  (several minutes)
    python paths.py quick      # one configuration, to test

Modes: LNAV (great circle), CTT (constant true track), CMT (constant magnetic track),
       CTH (constant true heading), CMH (constant magnetic heading).
"""
import datetime
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

import sat

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
KT = 1.852 / 3600.0                      # km/s per knot
SIG_BTO, SIG_BTO_LOGON = 29.0, 62.0      # microseconds (R1200 bursts; corrected log-on request)
SIG_BFO, SIG_BFO_CALL = 5.0, 7.0         # Hz
BIAS0, SIG_BIAS = 150.2, 2.0             # Hz (calibrated in sat.py at the gate and at the last ACARS report)
MODES = ["LNAV", "CTT", "CMT", "CTH", "CMH"]
FLS = [200, 250, 300, 350, 400]
DMACH = [0.0, -0.006]                    # Mach change per hour (0 = constant Mach; -0.006 ~ long-range-cruise slowdown)
LAT2 = np.arange(10.0, -8.01, -0.25)     # start latitudes on the 2nd arc

T = {name: sat.hms(tm) for name, tm, _, _ in sat.PINGS}
OBS_BTO = {name: b for name, _, b, _ in sat.PINGS}
OBS_BFO = {name: f for name, _, _, f in sat.PINGS}
ARCS_BTO = ["arc3", "arc4", "arc5", "arc6", "arc7"]
ARCS_BFO = ["arc2", "arc3", "arc4", "arc5", "call2", "arc6"]


def isa_pressure_hpa(fl):
    h = fl * 100 * 0.3048
    if h <= 11000:
        return 1013.25 * (1 - 2.25577e-5 * h) ** 5.25588
    return 226.321 * math.exp(-(h - 11000) / 6341.62)


def cas_kt(mach, fl):
    """Calibrated airspeed for a Mach number at a pressure altitude."""
    p = isa_pressure_hpa(fl)
    qc = p * ((1 + 0.2 * mach**2) ** 3.5 - 1)
    return 661.4786 * math.sqrt(5 * ((qc / 1013.25 + 1) ** (2 / 7) - 1))


class Atmos:
    """ERA5 winds, temperature and geopotential height on pressure levels (see get_era5.py)."""

    def __init__(self):
        ds = xr.open_dataset(HERE / "data" / "era5" / "era5_pl.nc")
        self.lat, self.lon, self.lev = ds.latitude.values, ds.longitude.values, ds.level.values.astype(float)
        self.t = ((ds.time.values - np.datetime64("2014-03-07T00:00")) / np.timedelta64(1, "s")).astype(float)
        self.f = {"u": ds.u_component_of_wind.values, "v": ds.v_component_of_wind.values,
                  "T": ds.temperature.values, "alt": ds.geopotential.values / 9.80665 / 1000.0}
        self.ds = ds

    def cube(self, fl):
        p = isa_pressure_hpa(fl)
        i = int(np.clip(np.searchsorted(self.lev, p) - 1, 0, len(self.lev) - 2))
        w = (math.log(p) - math.log(self.lev[i])) / (math.log(self.lev[i + 1]) - math.log(self.lev[i]))
        cb = {k: (1 - w) * a[:, i] + w * a[:, i + 1] for k, a in self.f.items()}
        cb.update(t0=self.t[0], nt=len(self.t), lat0=self.lat[0], lon0=self.lon[0],
                  ny=len(self.lat), nx=len(self.lon), fl=fl)
        return cb


def sample(cb, t, lat, lon):
    ft = (t - cb["t0"]) / 3600.0
    i = int(np.clip(math.floor(ft), 0, cb["nt"] - 2))
    a = ft - i
    fy = (cb["lat0"] - lat) / 0.25
    j = np.clip(np.floor(fy).astype(int), 0, cb["ny"] - 2)
    b = fy - j
    fx = (lon - cb["lon0"]) / 0.25
    k = np.clip(np.floor(fx).astype(int), 0, cb["nx"] - 2)
    c = fx - k
    w00, w10, w01, w11 = (1 - b) * (1 - c), b * (1 - c), (1 - b) * c, b * c
    out = []
    for name in ("u", "v", "T", "alt"):
        A = cb[name]
        lo = A[i, j, k] * w00 + A[i, j + 1, k] * w10 + A[i, j, k + 1] * w01 + A[i, j + 1, k + 1] * w11
        hi = A[i + 1, j, k] * w00 + A[i + 1, j + 1, k] * w10 + A[i + 1, j, k + 1] * w01 + A[i + 1, j + 1, k + 1] * w11
        out.append(lo * (1 - a) + hi * a)
    return out


_DECL = None


def declination(lat, lon):
    """Magnetic declination (degrees east) from IGRF for March 2014 at 11 km, bilinear on a 1-degree grid."""
    global _DECL
    if _DECL is None:
        f = HERE / "data" / "declination_2014.npy"
        if f.exists():
            _DECL = np.load(f)
        else:
            import ppigrf
            la, lo = np.arange(-55, 26.0), np.arange(60, 131.0)
            LO, LA = np.meshgrid(lo, la)
            be, bn, _ = ppigrf.igrf(LO, LA, 11.0, datetime.datetime(2014, 3, 8))
            _DECL = np.degrees(np.arctan2(be, bn)).reshape(LA.shape)
            f.parent.mkdir(exist_ok=True)
            np.save(f, _DECL)
    fy, fx = np.clip(lat + 55.0, 0, 79.999), np.clip(lon - 60.0, 0, 69.999)
    j, k = np.floor(fy).astype(int), np.floor(fx).astype(int)
    b, c = fy - j, fx - k
    D = _DECL
    return D[j, k] * (1 - b) * (1 - c) + D[j + 1, k] * b * (1 - c) + D[j, k + 1] * (1 - b) * c + D[j + 1, k + 1] * b * c


def _radii(lat_rad):
    s2 = np.sin(lat_rad) ** 2
    return sat.A_WGS * (1 - sat.E2) / (1 - sat.E2 * s2) ** 1.5, sat.A_WGS / np.sqrt(1 - sat.E2 * s2)


def fly(cb, mode, lat0, lon0, t0, psi0, mach0, dmach, t_out, dt=60.0):
    """Fly a batch of routes from (lat0, lon0) at time t0 and report the state at each time in t_out
    (all later than t0, or all earlier: the routes are then flown backwards).
    psi0 is the true track over the ground at t0 (degrees); the mode then decides what is held constant."""
    lat0, lon0, psi0, mach0 = (np.asarray(x, dtype=float) for x in (lat0, lon0, psi0, mach0))
    u, v, Tk, alt = sample(cb, t0, lat0, lon0)
    tas0 = mach0 * np.sqrt(1.4 * 287.053 * Tk) / 1000.0
    tr0 = np.radians(psi0)
    if mode in ("CTH", "CMH"):
        wc = (u * np.cos(tr0) - v * np.sin(tr0)) / 1000.0
        hold = tr0 - np.arcsin(np.clip(wc / tas0, -1, 1))        # heading that gives track psi0 at the start
        if mode == "CMH":
            hold = hold - np.radians(declination(lat0, lon0))
    elif mode == "CMT":
        hold = tr0 - np.radians(declination(lat0, lon0))
    elif mode == "CTT":
        hold = tr0
    else:                                                          # LNAV: Clairaut constant of the geodesic
        _, n0 = _radii(np.radians(lat0))
        hold = (n0 + alt) * np.cos(np.radians(lat0)) * np.sin(tr0)

    def vel(t, lat, lon):
        u, v, Tk, alt = sample(cb, t, lat, lon)
        la = np.radians(lat)
        mr, nr = _radii(la)
        mach = mach0 + dmach * (t - t0) / 3600.0
        tas = mach * np.sqrt(1.4 * 287.053 * Tk) / 1000.0
        ue, vn = u / 1000.0, v / 1000.0
        if mode in ("CTH", "CMH"):
            hdg = hold + (np.radians(declination(lat, lon)) if mode == "CMH" else 0.0)
            ve, vnn = tas * np.sin(hdg) + ue, tas * np.cos(hdg) + vn
            gs, trk = np.hypot(ve, vnn), np.arctan2(ve, vnn)
        else:
            if mode == "LNAV":
                trk = np.pi - np.arcsin(np.clip(hold / ((nr + alt) * np.cos(la)), -1, 1))
            elif mode == "CMT":
                trk = hold + np.radians(declination(lat, lon))
            else:
                trk = hold
            wa, wc = ue * np.sin(trk) + vn * np.cos(trk), ue * np.cos(trk) - vn * np.sin(trk)
            gs = wa + np.sqrt(np.maximum(tas**2 - wc**2, 0.0))
        dlat = np.degrees(gs * np.cos(trk) / (mr + alt))
        dlon = np.degrees(gs * np.sin(trk) / ((nr + alt) * np.cos(la)))
        return dlat, dlon, gs, trk, alt

    lat, lon, t = lat0.copy(), lon0.copy(), float(t0)
    out = []
    for tt in t_out:
        while abs(tt - t) > 1e-6:
            h = math.copysign(min(dt, abs(tt - t)), tt - t)
            k1a, k1o, *_ = vel(t, lat, lon)
            k2a, k2o, *_ = vel(t + h / 2, lat + k1a * h / 2, lon + k1o * h / 2)
            lat, lon, t = lat + k2a * h, lon + k2o * h, t + h
        _, _, gs, trk, alt = vel(t, lat, lon)
        out.append({"lat": lat.copy(), "lon": lon.copy(), "gs": gs / KT, "trk": np.degrees(trk) % 360.0, "alt": alt})
    return out


def ecef_v(lat, lon, alt):
    la, lo = np.radians(lat), np.radians(lon)
    n = sat.A_WGS / np.sqrt(1 - sat.E2 * np.sin(la) ** 2)
    return np.stack([(n + alt) * np.cos(la) * np.cos(lo), (n + alt) * np.cos(la) * np.sin(lo),
                     (n * (1 - sat.E2) + alt) * np.sin(la)], axis=-1)


def bto_v(t, lat, lon, alt):
    ps, _ = sat.sat_state(t)
    r = np.linalg.norm(ps - ecef_v(lat, lon, alt), axis=-1) + np.linalg.norm(ps - sat.GES)
    return 2 * r / sat.C_KM_S * 1e6 + sat.BTO_BIAS_US


def bfo_v(t, lat, lon, alt, gs_kt, trk_deg, roc_fpm=0.0):
    """Vectorised copy of sat.bfo (without the bias)."""
    ps, vs = sat.sat_state(t)
    la, lo, tr = np.radians(lat), np.radians(lon), np.radians(trk_deg)
    gs = gs_kt * KT
    e, n = gs * np.sin(tr), gs * np.cos(tr)
    up = np.zeros_like(e) + roc_fpm * 0.3048 / 60.0 / 1000.0
    sl, cl, so, co = np.sin(la), np.cos(la), np.sin(lo), np.cos(lo)
    vh = np.stack([-so * e - sl * co * n, co * e - sl * so * n, cl * n], axis=-1)
    va = vh + np.stack([cl * co * up, cl * so * up, sl * up], axis=-1)
    d = ps - ecef_v(lat, lon, alt)
    u = d / np.linalg.norm(d, axis=-1, keepdims=True)
    d_up = sat.F_UP / sat.C_KM_S * np.sum((va - vs) * u, axis=-1)
    dn = sat.SAT_NOMINAL - ecef_v(lat, lon, 0.0)
    un = dn / np.linalg.norm(dn, axis=-1, keepdims=True)
    d_comp = -sat.F_UP / sat.C_KM_S * np.sum(vh * un, axis=-1)
    ug = (sat.GES - ps) / np.linalg.norm(sat.GES - ps)
    d_down = sat.F_DOWN / sat.C_KM_S * float(np.dot(vs, ug))
    return d_up + d_comp + d_down + sat.sat_afc(t)


def arc_lon_v(t, bto_us, lat, alt):
    """Longitude east of the satellite where the predicted BTO equals bto_us (vectorised bisection)."""
    lat = np.asarray(lat, dtype=float)
    lo, hi = np.full(lat.shape, 64.5), np.full(lat.shape, 144.5)
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        below = bto_v(t, lat, mid, alt) < bto_us
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    return 0.5 * (lo + hi)


def residuals(cb, mode, dmach, lat2, psi0, mach0, d2, bias):
    """Normalised residual matrix (n_routes x 13) and the route states at the ping times."""
    alt2 = sample(cb, T["arc2"], lat2, np.full_like(lat2, 93.5))[3]
    lon2 = arc_lon_v(T["arc2"], OBS_BTO["arc2"] + d2, lat2, alt2)
    names = ["arc3", "arc4", "arc5", "call2", "arc6", "arc7"]
    st = dict(zip(names, fly(cb, mode, lat2, lon2, T["arc2"], psi0, mach0, dmach, [T[n] for n in names])))
    st["arc2"] = fly(cb, mode, lat2, lon2, T["arc2"], psi0, mach0, dmach, [T["arc2"]])[0]
    cols = []
    for n in ARCS_BTO:
        s = st[n]
        sig = SIG_BTO_LOGON if n == "arc7" else SIG_BTO
        cols.append((bto_v(T[n], s["lat"], s["lon"], s["alt"]) - OBS_BTO[n]) / sig)
    cols.append(np.zeros_like(lat2) + d2 / SIG_BTO)
    for n in ARCS_BFO:
        s = st[n]
        sig = SIG_BFO_CALL if n.startswith("call") else SIG_BFO
        cols.append((bfo_v(T[n], s["lat"], s["lon"], s["alt"], s["gs"], s["trk"]) + bias - OBS_BFO[n]) / sig)
    cols.append(np.zeros_like(lat2) + (bias - BIAS0) / SIG_BIAS)
    return np.stack(cols, axis=-1), st


def fit_config(args):
    mode, fl, dmach = args
    t_start = time.time()
    cb = Atmos().cube(fl)
    # coarse grid over initial track and Mach for every start latitude
    psi_g, mach_g = np.arange(150.0, 215.01, 1.0), np.arange(0.46, 0.881, 0.02)
    L, P, M = np.meshgrid(LAT2, psi_g, mach_g, indexing="ij")
    r, _ = residuals(cb, mode, dmach, L.ravel(), P.ravel(), M.ravel(), np.zeros(L.size), BIAS0)
    chi = np.sum(r**2, axis=1).reshape(L.shape)
    seeds = []
    for i in range(len(LAT2)):
        c = chi[i]
        pad = np.pad(c, 1, constant_values=np.inf)
        nb = np.min(np.stack([pad[1 + a:pad.shape[0] - 1 + a, 1 + b:pad.shape[1] - 1 + b]
                              for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0)]), axis=0)
        idx = np.argwhere(c <= nb)
        idx = sorted(idx, key=lambda q: c[q[0], q[1]])[:3]
        for a, b in idx:
            seeds.append((LAT2[i], psi_g[a], mach_g[b]))
    seeds = np.array(seeds)
    lat2, p = seeds[:, 0], np.column_stack([seeds[:, 1], seeds[:, 2], np.zeros(len(seeds)), np.full(len(seeds), BIAS0)])
    step = np.array([0.02, 0.0005, 2.0, 0.1])
    lam = np.full(len(p), 1e-2)
    r0, _ = residuals(cb, mode, dmach, lat2, p[:, 0], p[:, 1], p[:, 2], p[:, 3])
    c0 = np.sum(r0**2, axis=1)
    for _ in range(14):                                        # Levenberg-Marquardt, batched over all seeds
        J = np.zeros((len(p), r0.shape[1], 4))
        for k in range(4):
            q = p.copy()
            q[:, k] += step[k]
            rk, _ = residuals(cb, mode, dmach, lat2, q[:, 0], q[:, 1], q[:, 2], q[:, 3])
            J[:, :, k] = (rk - r0) / step[k]
        A = np.einsum("nik,nil->nkl", J, J)
        g = np.einsum("nik,ni->nk", J, r0)
        A += lam[:, None, None] * np.einsum("nkk->nk", A)[:, :, None] * np.eye(4)[None]
        try:
            dp = -np.linalg.solve(A, g[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            dp = -g * 0.0
        q = p + dp
        q[:, 1] = np.clip(q[:, 1], 0.40, 0.92)
        r1, _ = residuals(cb, mode, dmach, lat2, q[:, 0], q[:, 1], q[:, 2], q[:, 3])
        c1 = np.sum(r1**2, axis=1)
        ok = c1 < c0
        p[ok], r0[ok], c0[ok] = q[ok], r1[ok], c1[ok]
        lam = np.where(ok, lam / 3, lam * 5)
    r0, st = residuals(cb, mode, dmach, lat2, p[:, 0], p[:, 1], p[:, 2], p[:, 3])
    # where the same route was at 18:39:55 (first unanswered phone call) if flown backwards from the 2nd arc
    alt2 = sample(cb, T["arc2"], lat2, np.full_like(lat2, 93.5))[3]
    lon2 = arc_lon_v(T["arc2"], OBS_BTO["arc2"] + p[:, 2], lat2, alt2)
    back = fly(cb, mode, lat2, lon2, T["arc2"], p[:, 0], p[:, 1], dmach, [T["call1"]])[0]
    bfo_call1 = bfo_v(T["call1"], back["lat"], back["lon"], back["alt"], back["gs"], back["trk"]) + p[:, 3]
    rows = []
    for n in range(len(p)):
        chi_bto = float(np.sum(r0[n, :6] ** 2))
        chi_bfo = float(np.sum(r0[n, 6:] ** 2))
        rows.append({
            "mode": mode, "fl": fl, "dmach": dmach, "lat2": float(lat2[n]), "lon2": float(lon2[n]),
            "psi0": float(p[n, 0]), "mach0": float(p[n, 1]), "d2_us": float(p[n, 2]), "bias": float(p[n, 3]),
            "chi2_bto": chi_bto, "chi2_bfo": chi_bfo, "chi2": chi_bto + chi_bfo,
            "cas0_kt": cas_kt(float(p[n, 1]), fl),
            "end_lat": float(st["arc7"]["lat"][n]), "end_lon": float(st["arc7"]["lon"][n]),
            "end_trk": float(st["arc7"]["trk"][n]), "end_gs": float(st["arc7"]["gs"][n]),
            "bfo_res": [float(x) for x in (r0[n, 6:12] * np.array([SIG_BFO] * 4 + [SIG_BFO_CALL] + [SIG_BFO]))],
            "bto_res": [float(x) for x in (r0[n, :5] * np.array([SIG_BTO] * 4 + [SIG_BTO_LOGON]))],
            "lat_1840": float(back["lat"][n]), "lon_1840": float(back["lon"][n]), "bfo_1840": float(bfo_call1[n]),
            "pts": [[float(st[k]["lat"][n]), float(st[k]["lon"][n])] for k in ("arc2", "arc3", "arc4", "arc5", "arc6", "arc7")],
        })
    print(f"{mode} FL{fl} dM{dmach}: {len(rows)} fits, best chi2 {min(x['chi2'] for x in rows):.1f}, {time.time()-t_start:.0f}s", flush=True)
    return rows


def main():
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    configs = [("LNAV", 350, 0.0)] if quick else [(m, fl, dm) for m in MODES for fl in FLS for dm in DMACH]
    declination(np.array([0.0]), np.array([95.0]))             # build the declination grid once
    rows = []
    if quick:
        rows = fit_config(configs[0])
    else:
        with ProcessPoolExecutor(max_workers=6) as ex:
            for part in ex.map(fit_config, configs):
                rows += part
    RES.mkdir(exist_ok=True)
    out = RES / ("paths_quick.json" if quick else "paths.json")
    out.write_text(json.dumps({"sigma": {"bto": SIG_BTO, "bto_logon": SIG_BTO_LOGON, "bfo": SIG_BFO, "bfo_call": SIG_BFO_CALL,
                                         "bias0": BIAS0, "bias_sigma": SIG_BIAS},
                               "routes": rows}))
    good = sorted(rows, key=lambda x: x["chi2"])[:12]
    for x in good:
        print(f"{x['mode']:<4} FL{x['fl']} dM{x['dmach']:+.3f} lat2 {x['lat2']:+6.2f} psi {x['psi0']:6.2f} M {x['mach0']:.3f} "
              f"chi2 {x['chi2_bto']:.1f}+{x['chi2_bfo']:.1f} end {x['end_lat']:.2f} {x['end_lon']:.2f} bfo1840 {x['bfo_1840']:.0f}")


if __name__ == "__main__":
    main()
