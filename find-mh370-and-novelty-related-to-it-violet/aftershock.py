"""Was the 01:34:50 UTC HA01 signal an aftershock of the Mw 5.1 Carlsberg Ridge earthquake?

The catalogued earthquake of 2014-03-07 07:40:39 UTC (ISC 2.3131 N 66.8818 E) lies
271 km from the official fix for the HA01 signal and 16.7 h before it. If the
signal were a smaller earthquake at the same place, KAAM (709 km away) would record
a scaled copy of the mainshock's P wave at a known time.

Matched filter: the mainshock's three-component P wave at KAAM (1-4 Hz, 30 s) is
slid over the whole week. Reported: (a) every detection in the week, (b) the
largest correlation inside the time window the HA01 arrival requires, ranked
against all equal-length windows, (c) by injection of scaled copies into the
noise of 8 March 00:00-01:00, the smallest copy that would have been found.

    python aftershock.py      # writes results/aftershock.json
"""
import json

import numpy as np
from scipy import signal

import kaam
import polar
import scan
import seis

FS = polar.FS
BAND = (1.0, 4.0)
P_ONSET = seis.sec(2014, 3, 7, 7, 42, 14)      # 95 s after origin
TLEN = 30.0
DELAY_P = P_ONSET - kaam.MAIN["t0"]
C_RANGE = (1.475, 1.492)                       # km/s, brackets Curtin's 1.486 and the 1.48 used elsewhere
EPI_SLACK = 20.0                               # s, aftershock zone +-30 km


def ncc(x, tmpl):
    """Normalised cross-correlation of one component (NaN where data missing)."""
    ok = np.isfinite(x)
    y = np.where(ok, x, 0.0)
    n = len(tmpl)
    num = signal.fftconvolve(y, tmpl[::-1], mode="valid")
    c2 = np.concatenate([[0.0], np.cumsum(y ** 2)])
    en = c2[n:] - c2[:-n]
    bad = np.concatenate([[0], np.cumsum(~ok)])
    nb = bad[n:] - bad[:-n]
    out = num / np.sqrt(np.maximum(en, 1e-20) * np.sum(tmpl ** 2))
    out[nb > 0] = np.nan
    return out


def main():
    tr = {c[-1]: polar.bandpass(polar.week(c), *BAND) for c in ("BHZ", "BHN", "BHE")}
    i0 = int(P_ONSET * FS) - int(2 * FS)
    n = int(TLEN * FS)
    tm = {k: v[i0:i0 + n].copy() for k, v in tr.items()}
    cc = np.mean([ncc(tr[k], tm[k]) for k in "ZNE"], axis=0)          # index = window start sample
    med = np.nanmedian(cc)
    mad = 1.4826 * np.nanmedian(np.abs(cc - med))
    thr = med + 8 * mad
    # (a) detections over the week
    det = []
    w = np.where(np.isfinite(cc), cc, -1)
    idx = np.where(w > thr)[0]
    groups = np.split(idx, np.where(np.diff(idx) > FS * 5)[0] + 1) if len(idx) else []
    for g in groups:
        j = g[np.argmax(w[g])]
        origin = (j - i0) / FS + kaam.MAIN["t0"]
        det.append(dict(origin_utc=seis.hms(origin), cc=round(float(w[j]), 3),
                        amp_ratio_to_mainshock=round(float(sum(np.dot(tr[k][j:j + n], tm[k]) for k in "ZNE")
                                                           / sum(np.dot(tm[k], tm[k]) for k in "ZNE")), 4)))
    # (b) window required by the HA01 arrival
    dh = kaam.G.Inverse(kaam.MAIN["lat"], kaam.MAIN["lon"], *kaam.HA01)["s12"] / 1000
    t_lo = kaam.T_HA01 - dh / C_RANGE[0] - EPI_SLACK
    t_hi = kaam.T_HA01 - dh / C_RANGE[1] + EPI_SLACK
    a = int((t_lo + DELAY_P) * FS) - int(2 * FS)
    b = int((t_hi + DELAY_P) * FS) - int(2 * FS)
    obs = float(np.nanmax(cc[a:b]))
    L = b - a
    starts = np.arange(a % L, len(cc) - L, L)
    starts = starts[(starts + L <= a) | (starts >= b)]
    ctrl = np.array([np.nanmax(cc[s:s + L]) if np.isfinite(cc[s:s + L]).mean() > 0.5 else np.nan for s in starts])
    ctrl = ctrl[np.isfinite(ctrl)]
    p = (1 + np.sum(ctrl >= obs)) / (1 + len(ctrl))
    # (c) injection into the noise of 8 March 00:00-01:00
    rng = np.random.default_rng(0)
    n0, n1 = int(seis.sec(2014, 3, 8) * FS), int(seis.sec(2014, 3, 8, 1) * FS)
    starts = rng.integers(n0, n1 - n, 400)
    tt = sum(np.dot(tm[k], tm[k]) for k in "ZNE")
    inj = {}
    for s_fac in (0.3, 0.2, 0.1, 0.07, 0.05, 0.035, 0.025, 0.017, 0.012, 0.008):
        hits = 0
        for st in starts:
            c = np.mean([np.dot(tr[k][st:st + n] + s_fac * tm[k], tm[k])
                         / np.sqrt(np.sum((tr[k][st:st + n] + s_fac * tm[k]) ** 2) * np.sum(tm[k] ** 2)) for k in "ZNE"])
            hits += c > thr
        inj[s_fac] = round(hits / len(starts), 3)
    s90 = min((s for s, f in inj.items() if f >= 0.9), default=None)
    out = dict(
        template="KAAM Z/N/E 1-4 Hz, 30 s from 2 s before the mainshock P onset (07:42:14 UTC)",
        cc_median=round(float(med), 4), cc_mad=round(float(mad), 4), threshold_8mad=round(float(thr), 4),
        detections_in_week=det,
        required_origin_window_utc=[seis.hms(t_lo), seis.hms(t_hi)],
        required_P_window_at_kaam_utc=[seis.hms(t_lo + DELAY_P), seis.hms(t_hi + DELAY_P)],
        max_cc_in_window=round(obs, 4), cc_in_mad_units=round(float((obs - med) / mad), 2),
        p_empirical=round(float(p), 4), n_control_windows=int(len(ctrl)),
        injection_detection_fraction_by_amplitude_ratio=inj,
        smallest_copy_found_90pct=s90,
        magnitude_reading=None if s90 is None else dict(
            mainshock_mb_isc=4.8, amplitude_ratio=s90, delta_mb_if_amplitude_scales_as_mb=round(float(np.log10(1 / s90)), 2),
            note="1-4 Hz amplitude falls more slowly than mb for small events (corner frequency), so the true "
                 "limit is somewhat lower than mainshock mb minus this delta; treat it as conservative."))
    (scan.RES / "aftershock.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
