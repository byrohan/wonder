#!/usr/bin/env python
"""
wspr_test.py  --  A statistical test of the claim that archived WSPR spots can
detect / track an aircraft (the "GDTAAA" method applied to MH370).

Run:   python -I wspr_test.py          (re-runnable; the download is cached)

DATA
  Public WSPRnet monthly archive, March 2014 (one ~145 MB gzip file).
  Columns: spot id, unix time, reporter, reporter grid, SNR dB, frequency MHz,
  tx call, tx grid, power dBm, drift Hz/min, distance km, azimuth, band,
  version, code.

DESIGN (written down BEFORE any outcome number was looked at)
  Link        = (transmitter call, reporter call, band).
  Path        = short great-circle arc between the two grid-square centres.
                The "long path" is the rest of the same great circle; "full
                circle" = short OR long.  Short path is the primary analysis.
  Slot        = the 2-minute WSPR transmit slot; the aircraft position is
                evaluated at slot start + 60 s.
  SNR anomaly = |SNR - mean| > 1 SD, mean and SD (sample SD) taken over the
                same link's spots in the PREVIOUS 3 hours (needs >= 5 of them;
                otherwise the SNR flag is "undefined" and counts as not
                flagged).  Sensitivity variant: a centred +-3 h window.
  Drift anom. = reported drift != 0.
  "Any"       = SNR anomaly OR drift anomaly  (the primary flag).
  "Near"      = aircraft within X km of the path (X = 50 / 100 / 200 km),
                using the exact point-to-arc distance.

  TEST A  (aircraft position known: MH370, 16:42-18:22 UTC 7 March 2014)
    (a) anomaly rate of near-spots on 7 March  vs  the same geometry replayed
        ("phantom aircraft") on control days 1-6 and 9-14 March.
        p-values: Fisher exact vs pooled controls, exact binomial vs pooled
        control rate, and a day-level rank (permutation) p-value among 13 days
        (the honest one, because spots within a day are not independent).
    (b) near vs not-near spots in the same slots on 7 March (Fisher), and a
        difference-in-differences rank test (near minus far, 7 March vs the
        control days).
    (c) matched links: links that are near on 7 March AND on control days,
        paired Wilcoxon / sign test on their anomaly rates.

  TEST B  (base rate and random tracks, 18:22-00:20 UTC, night of 7-8 March)
    * base rate: share of ALL spots 18:00-00:30 UTC flagged on control nights.
    * 1000 random tracks "R1": from the last radar point at 18:22, great
      circle, heading uniform 0-360 deg, speed uniform 400-500 kt.
    * 1000 random tracks "R2" (southern-ocean-bound, closest look-alikes of
      the claimed route): last radar point -> NW tip of Sumatra -> great
      circle with heading uniform 150-230 deg, speed uniform 400-500 kt.
    * claimed track: last radar point -> 6.0N 94.5E -> 29.13S 99.93E at
      00:20, constant speed along the polyline.
    * statistic: number of anomalous link-slots within 100 km of the track
      (also: number of 2-min slots with >= 1 such link, and number of ALL
      links within 100 km).  Report the claimed track's percentile.
    * the same counting is repeated on the control nights (no MH370) as a
      second null: does the claimed geometry collect as many "detections" on
      nights when there was no aircraft?

  PART 5  links crossing the southern Indian Ocean box (10S-40S, 85-105E) per
          2-minute slot, 19:00-00:20 UTC, 7-8 March.

Nothing here was tuned after seeing results.

POST-HOC DESCRIPTIVE ADDITIONS (added after the first run; they change no test
statistic, threshold or p-value above):
  * Part 5 also reports long-path crossings restricted to links whose short
    path is >= 10,000 km, because the raw long-path count is dominated by
    short links (e.g. USA-USA) whose great circle merely happens to pass the
    antipodal Indian Ocean - not a path a 0.1-5 W signal can physically take.
  * Test A lists the individual short-path spots within 200 km of MH370 on
    7 March together with each link's ordinary (14-day) drift/flag rates.
"""
import os, sys, json, hashlib, urllib.request, re
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RES = os.path.join(HERE, "results")
os.makedirs(DATA, exist_ok=True)
os.makedirs(RES, exist_ok=True)

URL = "https://www.wsprnet.org/archive/wsprspots-2014-03.csv.gz"
GZ = os.path.join(DATA, "wsprspots-2014-03.csv.gz")
CACHE = os.path.join(DATA, "spots_2014-03-01_to_15.pkl")

R_KM = 6371.0
KT = 1.852                      # km/h per knot
T0 = 1393632000                 # 2014-03-01 00:00:00 UTC
DAY = 86400
T_END = T0 + 14 * DAY + 1800    # 2014-03-15 00:30 UTC
CONTROL_DAYS = [1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14]   # day of March
REAL_DAY = 7
RNG_SEED = 370
N_RANDOM = 1000


def ut(day, hh, mm):
    """Unix time of 'day of March 2014, hh:mm UTC' (hh may exceed 23)."""
    return T0 + (day - 1) * DAY + hh * 3600 + mm * 60


# ----------------------------------------------------------------- geometry
def unit(lat, lon):
    """lat/lon in degrees -> unit vector(s) on the sphere."""
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def latlon(v):
    return np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1))), np.degrees(np.arctan2(v[..., 1], v[..., 0]))


def ang(a, b):
    """Angle (radians) between unit vectors."""
    return np.arccos(np.clip(np.sum(a * b, axis=-1), -1, 1))


def slerp(a, b, f):
    """Point a fraction f of the way along the great circle from a to b."""
    w = ang(a, b)
    f = np.asarray(f)[..., None]
    if w < 1e-12:
        return np.broadcast_to(a, f.shape[:-1] + (3,)).copy()
    return (np.sin((1 - f) * w) * a + np.sin(f * w) * b) / np.sin(w)


def polyline_pos(wp, wt, t):
    """Position at times t along waypoints wp (n,3) reached at times wt (n,)."""
    t = np.clip(np.asarray(t, float), wt[0], wt[-1])
    out = np.zeros(t.shape + (3,))
    seg = np.clip(np.searchsorted(wt, t, side="right") - 1, 0, len(wt) - 2)
    for s in range(len(wt) - 1):
        m = seg == s
        if m.any():
            out[m] = slerp(wp[s], wp[s + 1], (t[m] - wt[s]) / (wt[s + 1] - wt[s]))
    return out


def gc_from(start, bearing_deg, delta):
    """Great circle leaving unit vector `start` on initial bearing; delta = angular distance (rad).
    bearing_deg and delta broadcast against each other; returns (...,3)."""
    z = np.array([0.0, 0.0, 1.0])
    east = np.cross(z, start); east /= np.linalg.norm(east)
    north = np.cross(start, east)
    th = np.radians(np.asarray(bearing_deg))[..., None]
    d = np.asarray(delta)[..., None]
    direction = north * np.cos(th) + east * np.sin(th)
    return start * np.cos(d) + direction * np.sin(d)


def bearing(a, b):
    """Initial bearing (deg) from unit vector a to b."""
    z = np.array([0.0, 0.0, 1.0])
    east = np.cross(z, a); east /= np.linalg.norm(east)
    north = np.cross(a, east)
    return np.degrees(np.arctan2(b @ east, b @ north)) % 360


def grid_to_latlon(g):
    """Maidenhead locator (4 or 6 chars) -> centre lat, lon; (nan, nan) if invalid."""
    if not isinstance(g, str):
        return (np.nan, np.nan)
    g = g.strip().upper()
    if not re.fullmatch(r"[A-R]{2}[0-9]{2}([A-X]{2})?", g):
        return (np.nan, np.nan)
    lon = (ord(g[0]) - 65) * 20 - 180 + int(g[2]) * 2
    lat = (ord(g[1]) - 65) * 10 - 90 + int(g[3])
    if len(g) == 6:
        lon += (ord(g[4]) - 65) * 5 / 60 + 2.5 / 60
        lat += (ord(g[5]) - 65) * 2.5 / 60 + 1.25 / 60
    else:
        lon += 1.0
        lat += 0.5
    return (lat, lon)


def path_dists(P, A, B, N, C1, C2):
    """Distance (radians) from each aircraft position P (T,3) to each path.
    A, B = path end points (S,3); N = unit normal of the path's great circle;
    C1 = N x A, C2 = B x N (pre-computed; used to tell whether the foot of the
    perpendicular falls on the short arc).  Returns (short, long) each (T,S)."""
    xt = np.arcsin(np.clip(np.abs(P @ N.T), 0, 1))            # cross-track distance to the full circle
    on_short = (P @ C1.T >= 0) & (P @ C2.T >= 0)
    d_end = np.minimum(np.arccos(np.clip(P @ A.T, -1, 1)), np.arccos(np.clip(P @ B.T, -1, 1)))
    return np.where(on_short, xt, d_end), np.where(on_short, d_end, xt)


# ------------------------------------------------------------------ loading
def download():
    """Fetch the archive once (single request, no retries); return size and sha256."""
    if not os.path.exists(GZ):
        print("downloading", URL)
        req = urllib.request.Request(URL, headers={"User-Agent": "wspr-research-script/1.0"})
        with urllib.request.urlopen(req, timeout=900) as r, open(GZ + ".part", "wb") as f:
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                f.write(b)
        os.replace(GZ + ".part", GZ)
    h = hashlib.sha256()
    with open(GZ, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return os.path.getsize(GZ), h.hexdigest()


def load_spots():
    """Parse the archive, keep 1 March 00:00 - 15 March 00:30 UTC, clean, cache."""
    if os.path.exists(CACHE):
        return pd.read_pickle(CACHE)
    names = ["id", "t", "rep", "rgrid", "snr", "freq", "tx", "tgrid", "pwr", "drift", "dist", "az", "band", "ver", "code"]
    keep = ["t", "rep", "rgrid", "snr", "tx", "tgrid", "drift", "dist", "band"]
    parts, n_month = [], 0
    for ch in pd.read_csv(GZ, header=None, names=names, usecols=keep, dtype=str, chunksize=1_000_000,
                          on_bad_lines="skip", na_filter=False):
        n_month += len(ch)
        ch["t"] = pd.to_numeric(ch["t"], errors="coerce")
        ch = ch[(ch["t"] >= T0) & (ch["t"] < T_END)]
        parts.append(ch)
    df = pd.concat(parts, ignore_index=True)
    n_window_raw = len(df)
    for c in ["snr", "drift", "dist", "band"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["t", "snr", "drift", "band"])
    df["t"] = df["t"].astype(np.int64)
    df["t"] -= df["t"] % 120                                   # start of the 2-minute slot
    # grids -> lat/lon (done once per distinct grid)
    for col, pre in [("tgrid", "t"), ("rgrid", "r")]:
        u = pd.unique(df[col])
        m = {g: grid_to_latlon(g) for g in u}
        ll = np.array([m[g] for g in df[col].values])
        df[pre + "lat"], df[pre + "lon"] = ll[:, 0], ll[:, 1]
    df = df.dropna(subset=["tlat", "rlat"])
    n_valid = len(df)
    df = df.drop_duplicates(subset=["t", "rep", "tx", "band"])  # the archive contains duplicate uploads
    n_dedup = len(df)
    A = unit(df["tlat"].values, df["tlon"].values)
    B = unit(df["rlat"].values, df["rlon"].values)
    w = ang(A, B)
    ok = (w > 1e-3) & (w < np.pi - 1e-3)                        # drop zero-length / antipodal paths (undefined circle)
    df = df[ok].reset_index(drop=True)
    df["gc_km"] = w[ok] * R_KM
    df.attrs["counts"] = dict(rows_in_month_file=int(n_month), rows_in_window_raw=int(n_window_raw),
                              rows_valid_grids=int(n_valid), rows_after_dedup=int(n_dedup),
                              rows_final=int(len(df)))
    df.to_pickle(CACHE)
    return df


def add_flags(df):
    """Add the anomaly flags described in the header (trailing 3 h primary, centred +-3 h variant)."""
    df["link"] = pd.factorize(df["tx"] + "|" + df["rep"] + "|" + df["band"].astype(int).astype(str))[0]
    df = df.sort_values(["link", "t"], kind="mergesort").reset_index(drop=True)
    snr = df["snr"].values.astype(np.int64)
    key = df["link"].values.astype(np.int64) * 10**8 + (df["t"].values - T0)
    cs = np.concatenate([[0], np.cumsum(snr)])
    cs2 = np.concatenate([[0], np.cumsum(snr * snr)])
    i = np.arange(len(df))
    lo = np.searchsorted(key, key - 10800, side="left")        # first spot of this link within the previous 3 h
    hi = np.searchsorted(key, key + 10800, side="right")       # one past the last spot within the next 3 h

    def flag(n, s, s2):
        with np.errstate(divide="ignore", invalid="ignore"):
            mean = s / n
            var = (s2 - n * mean * mean) / (n - 1)
            sd = np.sqrt(np.clip(var, 0, None))
            f = np.abs(snr - mean) > sd + 1e-9
        defined = n >= 5
        return np.where(defined, f, False), defined

    df["snr_anom"], df["snr_def"] = flag(i - lo, cs[i] - cs[lo], cs2[i] - cs2[lo])
    df["snr_anom_c"], df["snr_def_c"] = flag(hi - lo - 1, cs[hi] - cs[lo] - snr, cs2[hi] - cs2[lo] - snr * snr)
    df["drift_anom"] = df["drift"].values != 0
    df["any"] = df["snr_anom"] | df["drift_anom"]
    df["any_c"] = df["snr_anom_c"] | df["drift_anom"]
    return df.sort_values("t", kind="mergesort").reset_index(drop=True)


# ------------------------------------------------------------------- tracks
LAST_RADAR = unit(6.58, 96.34)
SUMATRA_TIP = unit(6.0, 94.5)
CLAIMED_END = unit(-29.13, 99.93)
OLD_CLAIMED_END = unit(-33.18, 95.30)
KNOWN_WP = unit(np.array([2.75, 6.94, 5.2, 6.58]), np.array([101.71, 103.59, 100.2, 96.34]))
KNOWN_T = np.array([16 * 3600 + 42 * 60, 17 * 3600 + 21 * 60, 17 * 3600 + 52 * 60, 18 * 3600 + 22 * 60], float)  # s of day
B_START = 18 * 3600 + 22 * 60           # 18:22 UTC, seconds of day
B_END = 24 * 3600 + 20 * 60             # 00:20 UTC next day


def claimed_track(tsec, end=CLAIMED_END):
    """Claimed route at constant speed along the polyline, 18:22 -> 00:20."""
    wp = np.stack([LAST_RADAR, SUMATRA_TIP, end])
    seg = np.array([ang(wp[0], wp[1]), ang(wp[1], wp[2])])
    wt = B_START + np.concatenate([[0], np.cumsum(seg)]) / seg.sum() * (B_END - B_START)
    return polyline_pos(wp, wt, tsec), dict(length_km=float(seg.sum() * R_KM),
                                           speed_kt=float(seg.sum() * R_KM / ((B_END - B_START) / 3600) / KT),
                                           time_at_sumatra_tip_utc_h=float(wt[1] / 3600))


def random_tracks(tsec, rng, n):
    """Returns positions (n_R1 + n_R2, len(tsec), 3) plus the drawn parameters."""
    dt_h = (np.asarray(tsec, float) - B_START) / 3600.0                      # hours since 18:22
    # R1: straight great circle from the last radar point, any heading
    hd1 = rng.uniform(0, 360, n); sp1 = rng.uniform(400, 500, n)
    P1 = gc_from(LAST_RADAR, hd1[:, None], (sp1[:, None] * KT * dt_h[None, :]) / R_KM)
    # R2: last radar point -> NW tip of Sumatra -> great circle heading 150-230 deg
    hd2 = rng.uniform(150, 230, n); sp2 = rng.uniform(400, 500, n)
    leg1 = ang(LAST_RADAR, SUMATRA_TIP)
    travelled = (sp2[:, None] * KT * dt_h[None, :]) / R_KM                   # radians along the route
    P2 = gc_from(SUMATRA_TIP, hd2[:, None], np.clip(travelled - leg1, 0, None))
    before = travelled < leg1
    if before.any():
        f = np.clip(travelled / leg1, 0, 1)
        Pleg = slerp(LAST_RADAR, SUMATRA_TIP, f)
        P2 = np.where(before[..., None], Pleg, P2)
    return np.concatenate([P1, P2]), dict(R1_heading=hd1, R1_speed=sp1, R2_heading=hd2, R2_speed=sp2)


# --------------------------------------------------------------- statistics
def block(d, mask):
    """Counts and rates of the flags for the spots selected by mask."""
    n = int(mask.sum())
    k_any = int(d["any"][mask].sum()); k_drift = int(d["drift"][mask].sum())
    n_def = int((mask & d["snr_def"]).sum()); k_snr = int(d["snr"][mask].sum())
    r = lambda k, m: (k / m) if m else None
    return dict(n_spots=n, n_links=int(len(np.unique(d["link"][mask]))), k_any=k_any, rate_any=r(k_any, n),
                k_drift=k_drift, rate_drift=r(k_drift, n), n_snr_defined=n_def, k_snr=k_snr, rate_snr=r(k_snr, n_def))


def rank_p(real, ctrl):
    """Day-level permutation p-values: where does the real day rank among the control days?"""
    ctrl = np.array([c for c in ctrl if c is not None], float)
    if real is None or len(ctrl) == 0:
        return dict(n_control_days=int(len(ctrl)), p_one_sided_higher=None, p_two_sided=None)
    p1 = (1 + np.sum(ctrl >= real)) / (len(ctrl) + 1)
    allv = np.concatenate([[real], ctrl]); c = allv.mean()
    p2 = np.sum(np.abs(allv - c) >= abs(real - c) - 1e-12) / len(allv)
    return dict(n_control_days=int(len(ctrl)), control_mean=float(ctrl.mean()), control_min=float(ctrl.min()),
                control_max=float(ctrl.max()), p_one_sided_higher=float(p1), p_two_sided=float(p2))


def fisher(k1, n1, k2, n2):
    if min(n1, n2) == 0:
        return None
    return float(stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1])


def pct(x, pop):
    """Percentile of x in pop: share of pop strictly below, plus half the ties."""
    pop = np.asarray(pop)
    return float(100 * (np.sum(pop < x) + 0.5 * np.sum(pop == x)) / len(pop))


def js(o):
    """Make numpy things JSON-serialisable."""
    if isinstance(o, dict):
        return {str(k): js(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [js(v) for v in o]
    if isinstance(o, np.ndarray):
        return js(o.tolist())
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, float) and np.isnan(o):
        return None
    return o


# ===================================================================== main
def main():
    out = {"design": __doc__.split("DESIGN")[1].strip()[:6000]}
    size, sha = download()
    out["data"] = dict(url=URL, gz_bytes=size, sha256=sha)
    df = load_spots()
    out["data"].update(df.attrs.get("counts", {}))
    df = add_flags(df)
    print("spots 1 Mar 00:00 - 15 Mar 00:30:", len(df))

    # sanity check of the grid conversion against the archive's own distance column
    dd = np.abs(df["gc_km"].values - df["dist"].values)
    out["data"]["median_abs_diff_vs_archive_distance_km"] = float(np.nanmedian(dd))
    out["data"]["share_within_20km_of_archive_distance"] = float(np.nanmean(dd < 20))
    out["data"]["n_links"] = int(df["link"].nunique())
    out["data"]["spots_per_day"] = {int(k): int(v) for k, v in ((df["t"] - T0) // DAY + 1).value_counts().sort_index().items()}

    # arrays used everywhere (df is sorted by time)
    t = df["t"].values
    A = unit(df["tlat"].values, df["tlon"].values)
    B = unit(df["rlat"].values, df["rlon"].values)
    N = np.cross(A, B); N /= np.linalg.norm(N, axis=1)[:, None]
    C1 = np.cross(N, A); C2 = np.cross(B, N)
    F = dict(any=df["any"].values, snr=df["snr_anom"].values, snr_def=df["snr_def"].values,
             drift=df["drift_anom"].values, any_c=df["any_c"].values, snr_c=df["snr_anom_c"].values,
             snr_def_c=df["snr_def_c"].values, link=df["link"].values)

    def sl(t0, t1):
        """Row range of spots with t0 <= slot start < t1."""
        return slice(np.searchsorted(t, t0, "left"), np.searchsorted(t, t1, "left"))

    # ---------------------------------------------------------------- TEST A
    print("Test A ...")
    slot_sod = np.arange(KNOWN_T[0], KNOWN_T[-1], 120)             # 16:42 ... 18:20, 50 slots
    rows = []
    for day in [REAL_DAY] + CONTROL_DAYS:
        for s in slot_sod:
            r = sl(ut(day, 0, 0) + s, ut(day, 0, 0) + s + 120)
            if r.stop == r.start:
                continue
            P = polyline_pos(KNOWN_WP, KNOWN_T, np.array([s + 60.0]))
            ds, dl = path_dists(P, A[r], B[r], N[r], C1[r], C2[r])
            rows.append(pd.DataFrame(dict(day=day, slot=s, row=np.arange(r.start, r.stop), d_short=ds[0] * R_KM, d_long=dl[0] * R_KM,
                                          **{k: v[r] for k, v in F.items()})))
    a = pd.concat(rows, ignore_index=True)
    a["snr"] = a["snr"] & a["snr_def"]
    d = {k: a[k].values for k in a.columns}
    is_real = d["day"] == REAL_DAY
    resA = dict(window_utc="16:42-18:22", n_slots=int(len(slot_sod)),
                spots_in_window_real_day=int(is_real.sum()),
                spots_in_window_control_days=int((~is_real).sum()),
                all_spots_real_day=block(d, is_real), all_spots_control_days=block(d, ~is_real))
    for pathname, dist in [("short_path", d["d_short"]), ("long_path", d["d_long"]),
                           ("full_circle", np.minimum(d["d_short"], d["d_long"]))]:
        for X in (50, 100, 200):
            near = dist <= X
            rb = block(d, near & is_real); cb = block(d, near & ~is_real)
            fb = block(d, ~near & is_real)
            per_day = {dy: block(d, near & (d["day"] == dy)) for dy in CONTROL_DAYS}
            per_day_far = {dy: block(d, ~near & (d["day"] == dy)) for dy in CONTROL_DAYS}
            e = dict(real_near=rb, control_near_pooled=cb, real_not_near=fb,
                     control_near_per_day={dy: dict(n=v["n_spots"], rate_any=v["rate_any"]) for dy, v in per_day.items()})
            tests = {}
            for flagname, kk, nn in [("any", "k_any", "n_spots"), ("snr", "k_snr", "n_snr_defined"), ("drift", "k_drift", "n_spots")]:
                rate = "rate_" + flagname
                tt = dict(real_rate=rb[rate], control_rate=cb[rate], not_near_rate=fb[rate])
                # (a) vs control days
                tt["a_fisher_p_vs_pooled_control"] = fisher(rb[kk], rb[nn], cb[kk], cb[nn])
                tt["a_binomial_p_vs_pooled_control_rate"] = (float(stats.binomtest(rb[kk], rb[nn], cb[rate]).pvalue)
                                                             if rb[nn] and cb[nn] and 0 < cb[rate] < 1 else None)
                tt["a_day_rank"] = rank_p(rb[rate], [per_day[dy][rate] for dy in CONTROL_DAYS])
                # (b) near vs not near on the real day, and difference-in-differences vs control days
                tt["b_fisher_p_near_vs_not_near"] = fisher(rb[kk], rb[nn], fb[kk], fb[nn])
                did_real = (rb[rate] - fb[rate]) if rb[rate] is not None and fb[rate] is not None else None
                did_ctrl = [(per_day[dy][rate] - per_day_far[dy][rate])
                            if per_day[dy][rate] is not None and per_day_far[dy][rate] is not None else None
                            for dy in CONTROL_DAYS]
                tt["b_diff_in_diff_real"] = did_real
                tt["b_diff_in_diff_day_rank"] = rank_p(did_real, did_ctrl)
                tests[flagname] = tt
            # (c) matched links (primary flag only)
            lr = pd.DataFrame(dict(link=d["link"][near & is_real], f=d["any"][near & is_real])).groupby("link")["f"].mean()
            lc = pd.DataFrame(dict(link=d["link"][near & ~is_real], f=d["any"][near & ~is_real])).groupby("link")["f"].mean()
            j = pd.concat([lr, lc], axis=1, keys=["real", "ctrl"]).dropna()
            diff = (j["real"] - j["ctrl"]).values
            mc = dict(n_matched_links=int(len(j)), mean_real=float(j["real"].mean()) if len(j) else None,
                      mean_control=float(j["ctrl"].mean()) if len(j) else None,
                      n_higher=int((diff > 0).sum()), n_lower=int((diff < 0).sum()), n_equal=int((diff == 0).sum()))
            nz = diff[diff != 0]
            mc["wilcoxon_p"] = float(stats.wilcoxon(nz).pvalue) if len(nz) >= 6 else None
            mc["sign_test_p"] = (float(stats.binomtest(int((nz > 0).sum()), len(nz), 0.5).pvalue) if len(nz) else None)
            e["tests"] = tests; e["c_matched_links"] = mc
            resA.setdefault(pathname, {})[f"{X}km"] = e
    # 95% CI (Wilson) for the primary cell, to show the power the data actually has
    pr = resA["short_path"]["200km"]["real_near"]
    if pr["n_spots"]:
        ci = stats.binomtest(pr["k_any"], pr["n_spots"]).proportion_ci(method="wilson")
        resA["short_path"]["200km"]["real_near_rate_any_wilson95"] = [float(ci.low), float(ci.high)]
    # post-hoc descriptive: the individual short-path spots within 200 km of the real aircraft
    nr = a[(a["day"] == REAL_DAY) & (a["d_short"] <= 200)]
    lst = []
    for _, q in nr.iterrows():
        s_ = df.iloc[int(q["row"])]
        lm = F["link"] == s_["link"]
        lst.append(dict(utc_hour=float(q["slot"] / 3600), tx=s_["tx"], tx_grid=s_["tgrid"], rx=s_["rep"], rx_grid=s_["rgrid"],
                        band_mhz=int(s_["band"]), snr=int(s_["snr"]), drift=int(s_["drift"]), path_km=float(s_["gc_km"]),
                        aircraft_to_path_km=float(q["d_short"]), snr_flag_defined=bool(q["snr_def"]),
                        snr_anomaly=bool(q["snr"]), drift_anomaly=bool(q["drift"]),
                        link_spots_in_14_days=int(lm.sum()), link_drift_nonzero_rate_14_days=float(F["drift"][lm].mean()),
                        link_any_flag_rate_14_days=float(F["any"][lm].mean())))
    resA["posthoc_short_path_spots_within_200km_on_7_March"] = lst
    out["test_A"] = resA

    # ---------------------------------------------------------------- TEST B
    print("Test B ...")
    # base rates, 18:00 - 00:30 UTC
    def base(day):
        r = sl(ut(day, 18, 0), ut(day, 24, 30))
        n = r.stop - r.start
        g = lambda k: F[k][r]
        nd, ndc = int(g("snr_def").sum()), int(g("snr_def_c").sum())
        return dict(n_spots=int(n), rate_any=float(g("any").mean()), rate_drift=float(g("drift").mean()),
                    n_snr_defined=nd, rate_snr_given_defined=float(g("snr").sum() / nd) if nd else None,
                    rate_any_given_snr_defined=float(g("any")[g("snr_def")].mean()) if nd else None,
                    centred_variant=dict(rate_any=float(g("any_c").mean()), n_snr_defined=ndc,
                                         rate_snr_given_defined=float(g("snr_c").sum() / ndc) if ndc else None,
                                         rate_any_given_snr_defined=float(g("any_c")[g("snr_def_c")].mean()) if ndc else None))
    nights = {dy: base(dy) for dy in CONTROL_DAYS + [REAL_DAY]}
    ctrl = [nights[dy] for dy in CONTROL_DAYS]
    wavg = lambda key, wkey: float(sum(c[key] * c[wkey] for c in ctrl) / sum(c[wkey] for c in ctrl))
    out["test_B_base_rate"] = dict(
        window_utc="18:00-00:30 (night starting on the listed day of March)",
        control_nights_pooled=dict(n_spots=int(sum(c["n_spots"] for c in ctrl)),
                                   rate_any=wavg("rate_any", "n_spots"), rate_drift=wavg("rate_drift", "n_spots"),
                                   n_snr_defined=int(sum(c["n_snr_defined"] for c in ctrl)),
                                   rate_snr_given_defined=wavg("rate_snr_given_defined", "n_snr_defined"),
                                   rate_any_given_snr_defined=wavg("rate_any_given_snr_defined", "n_snr_defined"),
                                   centred_rate_any=float(sum(c["centred_variant"]["rate_any"] * c["n_spots"] for c in ctrl)
                                                          / sum(c["n_spots"] for c in ctrl))),
        per_night=nights)

    # tracks
    rng = np.random.default_rng(RNG_SEED)
    slots_B = np.arange(B_START, B_END, 120)                        # 18:22 ... 00:18 -> 179 slots
    mid = slots_B + 60.0
    Pc, claimed_info = claimed_track(mid)
    Pold, old_info = claimed_track(mid, OLD_CLAIMED_END)
    Pr, params = random_tracks(mid, rng, N_RANDOM)
    Pall = np.concatenate([Pc[None], Pold[None], Pr])               # track 0 = claimed, 1 = former claim, then R1, R2
    T = Pall.shape[0]
    iR1 = slice(2, 2 + N_RANDOM); iR2 = slice(2 + N_RANDOM, 2 + 2 * N_RANDOM)
    X_B = 100.0 / R_KM
    flagcols = ["any", "snr", "drift", "any_c"]

    def count_night(day):
        """For every track: link-slots within 100 km (all / flagged) and slots with >=1 flagged link."""
        res = {p: dict(all=np.zeros(T), slots_any=np.zeros(T), slots_with_link=np.zeros(T),
                       **{f: np.zeros(T) for f in flagcols}) for p in ("short_path", "full_circle")}
        for si, s in enumerate(slots_B):
            r = sl(ut(day, 0, 0) + s, ut(day, 0, 0) + s + 120)
            if r.stop == r.start:
                continue
            ds, dl = path_dists(Pall[:, si, :], A[r], B[r], N[r], C1[r], C2[r])
            fl = np.stack([F["any"][r], F["snr"][r] & F["snr_def"][r], F["drift"][r], F["any_c"][r]], axis=1).astype(float)
            for p, near in (("short_path", ds <= X_B), ("full_circle", np.minimum(ds, dl) <= X_B)):
                nf = near.astype(float)
                k = nf @ fl
                res[p]["all"] += nf.sum(1)
                res[p]["slots_with_link"] += nf.sum(1) > 0
                res[p]["slots_any"] += k[:, 0] > 0
                for j, f in enumerate(flagcols):
                    res[p][f] += k[:, j]
        return res

    real = count_night(REAL_DAY)
    ctrl_n = {}
    for dy in CONTROL_DAYS:
        ctrl_n[dy] = count_night(dy)
        print("  control night", dy, "done")

    def summarize(res, p):
        r = res[p]; o = {}
        for label, i in (("claimed_29.13S_99.93E", 0), ("former_claim_33.18S_95.30E", 1)):
            e = {}
            for stat in ("any", "slots_any", "all", "snr", "drift", "any_c", "slots_with_link"):
                e[stat] = dict(value=float(r[stat][i]),
                               percentile_in_R1=pct(r[stat][i], r[stat][iR1]),
                               percentile_in_R2=pct(r[stat][i], r[stat][iR2]))
            e["anomalous_share_of_near_links"] = float(r["any"][i] / r["all"][i]) if r["all"][i] else None
            o[label] = e
        for name, ii in (("R1", iR1), ("R2", iR2)):
            o[name] = {stat: dict(mean=float(r[stat][ii].mean()), median=float(np.median(r[stat][ii])),
                                  p05=float(np.percentile(r[stat][ii], 5)), p95=float(np.percentile(r[stat][ii], 95)),
                                  min=float(r[stat][ii].min()), max=float(r[stat][ii].max()))
                       for stat in ("any", "slots_any", "all")}
            tot_all = r["all"][ii].sum()
            o[name]["anomalous_share_of_near_links_pooled"] = float(r["any"][ii].sum() / tot_all) if tot_all else None
        return o

    resB = dict(n_slots=int(len(slots_B)), threshold_km=100, n_random_each=N_RANDOM, seed=RNG_SEED,
                claimed_track=claimed_info, former_claim_track=old_info,
                tracks_definition=dict(R1="great circle from 6.58N 96.34E at 18:22, heading U(0,360), speed U(400,500) kt",
                                       R2="6.58N 96.34E -> 6.0N 94.5E -> great circle heading U(150,230), speed U(400,500) kt"),
                statistics=dict(any="flagged (SNR or drift) link-slots within 100 km", slots_any="2-min slots with >=1 flagged link within 100 km",
                                all="all link-slots within 100 km", any_c="as 'any' but centred +-3h SNR window"),
                real_night={p: summarize(real, p) for p in ("short_path", "full_circle")})
    # second null: the claimed geometry on nights with no MH370
    cn = {}
    for p in ("short_path", "full_circle"):
        e = {}
        for stat in ("any", "slots_any", "all"):
            vals = {dy: float(ctrl_n[dy][p][stat][0]) for dy in CONTROL_DAYS}
            rv = float(real[p][stat][0])
            e[stat] = dict(real_night=rv, control_nights=vals, **rank_p(rv, list(vals.values())))
        e["claimed_percentile_in_R2_any_by_control_night"] = {dy: pct(ctrl_n[dy][p]["any"][0], ctrl_n[dy][p]["any"][iR2]) for dy in CONTROL_DAYS}
        e["claimed_percentile_in_R1_any_by_control_night"] = {dy: pct(ctrl_n[dy][p]["any"][0], ctrl_n[dy][p]["any"][iR1]) for dy in CONTROL_DAYS}
        e["claimed_anomalous_share_of_near_links"] = dict(
            real_night=float(real[p]["any"][0] / real[p]["all"][0]) if real[p]["all"][0] else None,
            control_nights_pooled=float(sum(ctrl_n[dy][p]["any"][0] for dy in CONTROL_DAYS) /
                                        max(1.0, sum(ctrl_n[dy][p]["all"][0] for dy in CONTROL_DAYS))))
        cn[p] = e
    resB["claimed_geometry_on_control_nights"] = cn
    out["test_B_random_tracks"] = resB

    # ---------------------------------------------------------------- PART 5
    print("Part 5 ...")
    r5 = sl(ut(7, 19, 0), ut(7, 24, 20))
    sub = df.iloc[r5.start:r5.stop]
    n5 = len(sub)
    A5, B5 = A[r5], B[r5]
    # work on distinct geographic paths, sampling points every <= 0.25 degrees of arc
    pk = (sub["tgrid"].str.upper() + ">" + sub["rgrid"].str.upper()).values
    upk, first, inv = np.unique(pk, return_index=True, return_inverse=True)
    a_, b_ = A5[first], B5[first]
    w = ang(a_, b_)
    e2 = b_ - (np.sum(a_ * b_, 1))[:, None] * a_; e2 /= np.linalg.norm(e2, axis=1)[:, None]

    def crosses(theta):                      # theta (U, K) angles from the transmitter along the circle
        cs_, sn_ = np.cos(theta), np.sin(theta)
        z = cs_ * a_[:, 2:3] + sn_ * e2[:, 2:3]
        x = cs_ * a_[:, 0:1] + sn_ * e2[:, 0:1]
        y = cs_ * a_[:, 1:2] + sn_ * e2[:, 1:2]
        la = np.degrees(np.arcsin(np.clip(z, -1, 1))); lo = np.degrees(np.arctan2(y, x))
        return ((la >= -40) & (la <= -10) & (lo >= 85) & (lo <= 105)).any(1)

    cs_short = crosses(w[:, None] * np.linspace(0, 1, 721)[None, :])
    cs_long = crosses(w[:, None] + (2 * np.pi - w)[:, None] * np.linspace(0, 1, 1441)[None, :])
    x_short, x_long = cs_short[inv], cs_long[inv]
    slots5 = np.arange(ut(7, 19, 0), ut(7, 24, 20), 120)
    tt5 = sub["t"].values

    def per_slot(mask, anymask):
        c = np.array([int(mask[tt5 == s].sum()) for s in slots5])
        ca = np.array([int((mask & anymask)[tt5 == s].sum()) for s in slots5])
        lk = sub["link"].values[mask]
        return dict(total_link_slots=int(c.sum()), distinct_links=int(len(np.unique(lk))),
                    distinct_geographic_paths=int(len(np.unique(pk[mask]))),
                    per_slot_mean=float(c.mean()), per_slot_median=float(np.median(c)), per_slot_min=int(c.min()),
                    per_slot_max=int(c.max()), slots_with_zero_links=int((c == 0).sum()),
                    slots_with_fewer_than_3_links=int((c < 3).sum()),
                    flagged_link_slots=int(ca.sum()), per_slot_counts=c.tolist())
    an5 = F["any"][r5]
    out["part5_southern_indian_ocean_coverage"] = dict(
        box="lat 10S-40S, lon 85E-105E", window_utc="19:00-00:20, 7-8 March 2014", n_slots=int(len(slots5)),
        spots_worldwide_in_window=int(n5), spots_worldwide_per_slot_mean=float(n5 / len(slots5)),
        short_path=per_slot(x_short, an5), long_path=per_slot(x_long, an5), short_or_long=per_slot(x_short | x_long, an5))
    # post-hoc descriptive: how much of the long-path "coverage" comes from links that are short on the ground
    g5 = sub["gc_km"].values
    out["part5_southern_indian_ocean_coverage"]["posthoc_long_path_only_links_with_short_path_ge_10000km"] = per_slot(x_long & (g5 >= 10000), an5)
    out["part5_southern_indian_ocean_coverage"]["posthoc_share_of_long_path_crossings_from_links_shorter_than_3000km"] = (
        float((x_long & (g5 < 3000)).sum() / max(1, x_long.sum())))
    out["part5_southern_indian_ocean_coverage"]["posthoc_median_short_path_km_of_long_path_crossers"] = (
        float(np.median(g5[x_long])) if x_long.any() else None)
    # which stations supply the short-path coverage (for context)
    if x_short.any():
        top = (sub["tx"][x_short] + " (" + sub["tgrid"][x_short] + ") -> " + sub["rep"][x_short] + " (" + sub["rgrid"][x_short] + ") "
               + sub["band"][x_short].astype(int).astype(str) + " MHz").value_counts().head(10)
        out["part5_southern_indian_ocean_coverage"]["top_short_path_links"] = {k: int(v) for k, v in top.items()}

    # ------------------------------------------------------------------ save
    with open(os.path.join(RES, "wspr_test.json"), "w") as f:
        json.dump(js(out), f, indent=1)

    # ---------------------------------------------------------------- figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
        r = real["short_path"]["any"]
        bins = np.linspace(0, max(r.max(), 1), 40)
        ax[0].hist(r[iR1], bins=bins, alpha=0.6, label="R1: random, any heading (n=%d)" % N_RANDOM)
        ax[0].hist(r[iR2], bins=bins, alpha=0.6, label="R2: random, southern ocean (n=%d)" % N_RANDOM)
        ax[0].axvline(r[0], color="k", lw=2, label="claimed track (29.13S 99.93E)")
        ax[0].axvline(r[1], color="k", lw=1, ls="--", label="former claim (33.18S 95.30E)")
        ax[0].set_yscale("log"); ax[0].set_xlabel("flagged link-slots within 100 km, 18:22-00:20 UTC (short path)")
        ax[0].set_ylabel("number of tracks"); ax[0].set_title("Test B: 'detections' collected by random tracks"); ax[0].legend(fontsize=7)
        c5 = out["part5_southern_indian_ocean_coverage"]
        hrs = 19 + np.arange(len(slots5)) * 2 / 60
        ax[1].step(hrs, c5["short_or_long"]["per_slot_counts"], where="post", label="short or long path", lw=1)
        ax[1].step(hrs, c5["short_path"]["per_slot_counts"], where="post", label="short path only", lw=1)
        ax[1].set_xlabel("UTC hour (24+ = 8 March)"); ax[1].set_ylabel("links crossing box per 2-min slot")
        ax[1].set_title("Links crossing 10S-40S, 85-105E"); ax[1].legend(fontsize=7)
        e = out["test_A"]["short_path"]["200km"]
        days = CONTROL_DAYS
        vals = [e["control_near_per_day"][dy]["rate_any"] for dy in days]
        ax[2].bar([str(dy) for dy in days], [v if v is not None else 0 for v in vals], color="0.6", label="control days (phantom)")
        if e["real_near"]["rate_any"] is not None:
            ax[2].axhline(e["real_near"]["rate_any"], color="r", label="7 March (MH370 really there), n=%d" % e["real_near"]["n_spots"])
        ax[2].set_xlabel("day of March 2014"); ax[2].set_ylabel("share of near-spots flagged")
        ax[2].set_title("Test A: paths within 200 km of MH370's known track"); ax[2].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(RES, "wspr_test.png"), dpi=130)
    except Exception as ex:                                        # the figure is optional
        print("figure failed:", ex)
    print("done ->", os.path.join(RES, "wspr_test.json"))


if __name__ == "__main__":
    main()
