"""Shared pieces: 7th-arc geometry, travel times, and standardised envelope series.

Everything is referenced to EPOCH (2014-03-05T00:00:00 UTC) in whole seconds.
"""
import datetime as dt
import functools
import pathlib

import numpy as np
from obspy import read
from obspy.geodetics import gps2dist_azimuth
from scipy import ndimage, signal

HERE = pathlib.Path(__file__).parent
DATA = HERE / "data"
EPOCH = dt.datetime(2014, 3, 5)
NSEC = 7 * 86400

# --- 7th arc -----------------------------------------------------------------
# Constants: Ashton et al. 2014 (J. Navigation 68, doi:10.1017/S037346331400068X),
# Tables 2-4: Perth ground station and satellite ECEF (km) at 00:10 and 00:20 UTC,
# interpolated to 00:19:29; BTO bias 495,679 us. Same constants as used in R7/R14
# of the shared log (re-typed here, checked against a published site below).
PERTH = np.array([-2368.8, 4881.1, -3342.0]) * 1e3
SAT = 1e3 * (np.array([18177.5, 38051.7, 440.0]) * (31 / 600)
             + np.array([18178.4, 38050.8, 390.5]) * (569 / 600))
C_LIGHT = 299792458.0
BIAS_US = 495679.0
A_WGS, F_WGS = 6378137.0, 1 / 298.257223563
E2 = F_WGS * (2 - F_WGS)


def ecef(lat, lon, h=0.0):
    la, lo = np.radians(lat), np.radians(lon)
    n = A_WGS / np.sqrt(1 - E2 * np.sin(la) ** 2)
    return np.array([(n + h) * np.cos(la) * np.cos(lo),
                     (n + h) * np.cos(la) * np.sin(lo),
                     (n * (1 - E2) + h) * np.sin(la)])


def arc_range(bto_us=18400.0):
    """Aircraft-satellite range (m) implied by a burst timing offset."""
    return (bto_us + BIAS_US) * 1e-6 * C_LIGHT / 2 - np.linalg.norm(PERTH - SAT)


def arc_lon(lat, bto_us=18400.0, h=0.0):
    """Longitude (east of the satellite) where the arc crosses a latitude."""
    target = arc_range(bto_us)
    lo, hi = 64.5, 64.5 + 80.0
    f = lambda x: np.linalg.norm(ecef(lat, x, h) - SAT) - target
    if f(lo) > 0 or f(hi) < 0:
        return np.nan
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def arc_points(lat_min=-45.0, lat_max=-12.0, step=0.1, bto_us=18400.0, h=0.0):
    lats = np.round(np.arange(lat_min, lat_max + 1e-9, step), 4)
    lons = np.array([arc_lon(x, bto_us, h) for x in lats])
    return lats, lons


def dist_km(lat1, lon1, lat2, lon2):
    return gps2dist_azimuth(lat1, lon1, lat2, lon2)[0] / 1000.0


def azimuth(lat1, lon1, lat2, lon2):
    return gps2dist_azimuth(lat1, lon1, lat2, lon2)[1]


def sec(y, mo, d, h=0, mi=0, s=0.0):
    """Seconds since EPOCH."""
    return (dt.datetime(y, mo, d, h, mi) - EPOCH).total_seconds() + s


def hms(t):
    return (EPOCH + dt.timedelta(seconds=float(t))).strftime("%m-%d %H:%M:%S")


# --- envelopes ---------------------------------------------------------------
def band_power(net, sta, loc, cha, band=(2.0, 8.0)):
    """Mean squared band-passed amplitude in 1 s bins since EPOCH (NaN where no data)."""
    ssum = np.zeros(NSEC)
    cnt = np.zeros(NSEC)
    fs_seen = None
    for f in sorted(DATA.glob(f"{net}.{sta}.{loc.replace('-', '')}.{cha}.*.mseed")):
        st = read(str(f))
        for tr in st:
            fs = tr.stats.sampling_rate
            if tr.stats.npts < fs * 60:
                continue
            fs_seen = fs
            x = tr.data.astype(float)
            x -= x.mean()
            hi = min(band[1], 0.45 * fs)
            sos = signal.butter(4, [band[0], hi], btype="band", fs=fs, output="sos")
            y = signal.sosfiltfilt(sos, x)
            t0 = (tr.stats.starttime.datetime - EPOCH).total_seconds()
            idx = np.floor(t0 + np.arange(tr.stats.npts) / fs).astype(int)
            ok = (idx >= 0) & (idx < NSEC)
            # drop filter edge effects (5 s at each end of every segment)
            edge = int(5 * fs)
            ok[:edge] = False
            ok[-edge:] = False
            ssum += np.bincount(idx[ok], weights=y[ok] ** 2, minlength=NSEC)[:NSEC]
            cnt += np.bincount(idx[ok], minlength=NSEC)[:NSEC]
    if fs_seen is None:
        return np.full(NSEC, np.nan)
    p = np.full(NSEC, np.nan)
    good = cnt >= 0.5 * fs_seen
    p[good] = ssum[good] / cnt[good]
    return p


def nan_boxcar(x, n):
    v = np.where(np.isfinite(x), x, 0.0)
    m = np.isfinite(x).astype(float)
    k = np.ones(n)
    num = np.convolve(v, k, mode="same")
    den = np.convolve(m, k, mode="same")
    out = np.full_like(x, np.nan)
    ok = den >= 0.6 * n
    out[ok] = num[ok] / den[ok]
    return out


def zscore(p, smooth=10, bg=1800, dec=10):
    """Robust z-score of log power against a running median/MAD background.

    p: 1 Hz power; smooth: boxcar seconds; bg: background window in seconds.
    """
    ps = nan_boxcar(p, smooth)
    lg = np.log10(ps)
    lg[~np.isfinite(lg)] = np.nan
    fill = np.nanmedian(lg)
    x = np.where(np.isfinite(lg), lg, fill)
    xd = x[::dec]
    size = bg // dec + 1
    med = ndimage.median_filter(xd, size=size, mode="nearest")
    mad = ndimage.median_filter(np.abs(xd - med), size=size, mode="nearest")
    t = np.arange(len(x))
    med_f = np.interp(t, t[::dec], med)
    mad_f = np.interp(t, t[::dec], mad)
    z = (x - med_f) / (1.4826 * np.maximum(mad_f, 1e-3))
    z[~np.isfinite(lg)] = np.nan
    return z


@functools.lru_cache(maxsize=None)
def station_z(net, sta, loc, cha, band=(2.0, 8.0)):
    cache = DATA / f"z_{net}.{sta}.{cha}_{band[0]:g}-{band[1]:g}.npy"
    if cache.exists():
        return np.load(cache)
    z = zscore(band_power(net, sta, loc, cha, band))
    np.save(cache, z)
    return z
