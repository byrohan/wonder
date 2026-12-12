"""Does the KAAM burst at 00:30:07 UTC on 8 March look like an ocean-borne arrival?

Reference: the T phase of the catalogued Carlsberg Ridge earthquake 17 h earlier
(Mw 5.1, 2014-03-07 07:40:39), recorded at the same station from almost the same
direction. For every 2-8 Hz burst of the week at KAAM (vertical z >= 5) compute
three-component descriptors and ask how many of the ~180 other bursts resemble the
reference as closely as the candidate does.

Descriptors (2-8 Hz, noise-corrected using the 60 s before each burst):
  log N/Z and log E/Z amplitude ratios, horizontal polarisation azimuth (mod 180),
  rectilinearity of horizontal motion, log (4-8 Hz)/(2-4 Hz) vertical power.

    python polar.py       # writes results/polar.json, results/kaam_bursts.csv
"""
import csv
import json

import numpy as np
from obspy import read
from scipy import signal

import kaam
import scan
import seis

FS = 20.0
N = int(seis.NSEC * FS)


def week(cha):
    x = np.full(N, np.nan)
    for f in sorted(seis.DATA.glob(f"GE.KAAM..{cha}.*.mseed")):
        for tr in read(str(f)):
            assert abs(tr.stats.sampling_rate - FS) < 1e-6, tr.stats.sampling_rate
            i0 = int(round((tr.stats.starttime.datetime - seis.EPOCH).total_seconds() * FS))
            d = tr.data.astype(float)
            a, b = max(i0, 0), min(i0 + len(d), N)
            if b > a:
                x[a:b] = d[a - i0:b - i0]
    return x


def bandpass(x, f1, f2):
    ok = np.isfinite(x)
    y = np.where(ok, x, 0.0)
    y -= y[ok].mean()
    sos = signal.butter(4, [f1, f2], btype="band", fs=FS, output="sos")
    y = signal.sosfiltfilt(sos, y)
    y[~ok] = np.nan
    return y


def describe(tr, t0, t1):
    """tr: dict of band-passed traces; window [t0, t1) in seconds since EPOCH."""
    a, b = int(t0 * FS), int(t1 * FS)
    na, nb = int((t0 - 80) * FS), int((t0 - 20) * FS)
    if na < 0 or b > N:
        return None
    seg = {k: v[a:b] for k, v in tr.items()}
    noi = {k: v[na:nb] for k, v in tr.items()}
    if any(np.isnan(s).any() for s in seg.values()) or any(np.isnan(s).any() for s in noi.values()):
        return None
    ex = {k: max(np.mean(seg[k] ** 2) - np.mean(noi[k] ** 2), 1e-12) for k in seg}
    snr = np.mean(seg["Z"] ** 2) / np.mean(noi["Z"] ** 2)
    c = np.cov(np.vstack([seg["N"], seg["E"]])) - np.cov(np.vstack([noi["N"], noi["E"]]))
    w, v = np.linalg.eigh(c)
    az = np.degrees(np.arctan2(v[1, 1], v[0, 1])) % 180.0      # azimuth of major axis, east of north
    rect = 1 - max(w[0], 0) / w[1] if w[1] > 0 else np.nan
    return dict(nz=0.5 * np.log10(ex["N"] / ex["Z"]), ez=0.5 * np.log10(ex["E"] / ex["Z"]),
                az=az, rect=rect, hf=np.log10(ex["Zhi"] / ex["Zlo"]) if ex["Zhi"] > 1e-11 and ex["Zlo"] > 1e-11 else np.nan,
                snr=snr)


def dist(a, b):
    daz = abs(a["az"] - b["az"])
    daz = min(daz, 180 - daz)
    return float(np.sqrt(((a["nz"] - b["nz"]) / 0.2) ** 2 + ((a["ez"] - b["ez"]) / 0.2) ** 2 + (daz / 20.0) ** 2))


def main():
    raw = {c[-1]: week(c) for c in ("BHZ", "BHN", "BHE")}
    tr = {k: bandpass(v, 2.0, 8.0) for k, v in raw.items()}
    tr["Zlo"] = bandpass(raw["Z"], 2.0, 4.0)
    tr["Zhi"] = bandpass(raw["Z"], 4.0, 8.0)
    z = scan.load_z((2.0, 8.0))["KAAM"]
    bl = kaam.bursts(z, 5.0)
    cand_t = seis.sec(2014, 3, 8, 0, 30, 7)
    ref_t = (seis.sec(2014, 3, 7, 7, 48, 20), seis.sec(2014, 3, 7, 7, 50, 4))
    rows = []
    for s, e, zm in bl:
        d = describe(tr, s - 3, e + 4)
        if d is None:
            continue
        d.update(start=seis.hms(s), dur=e - s + 1, zmax=round(zm, 1), t=s)
        rows.append(d)
    ref = describe(tr, ref_t[0] - 3, ref_t[1] + 4)
    refs = {"mainshock_T": ref,
            "mainshock_P": describe(tr, seis.sec(2014, 3, 7, 7, 42, 8), seis.sec(2014, 3, 7, 7, 42, 30)),
            "mainshock_S": describe(tr, seis.sec(2014, 3, 7, 7, 43, 18), seis.sec(2014, 3, 7, 7, 43, 45))}
    cand = min(rows, key=lambda r: abs(r["t"] - cand_t))
    assert abs(cand["t"] - cand_t) < 30
    others = [r for r in rows if r is not cand and not (ref_t[0] - 420 <= r["t"] <= ref_t[1] + 60)]
    for r in rows:
        r["d_ref"] = dist(r, ref)
    n_close = sum(r["d_ref"] <= cand["d_ref"] for r in others)
    geo = kaam.G.Inverse(*scan.coords("KAAM"), 2.11, 69.31)
    geo_m = kaam.G.Inverse(*scan.coords("KAAM"), kaam.MAIN["lat"], kaam.MAIN["lon"])
    def rnd(d):
        o = {}
        for k, v in d.items():
            if k == "t":
                continue
            o[k] = round(float(v), 3) if isinstance(v, (float, np.floating)) else (int(v) if isinstance(v, np.integer) else v)
        return o
    out = dict(
        back_azimuth_kaam_to_fix=round(geo["azi1"] % 360, 1),
        back_azimuth_kaam_to_mainshock=round(geo_m["azi1"] % 360, 1),
        reference=rnd(ref), other_phases={k: rnd(v) for k, v in refs.items() if k != "mainshock_T"},
        candidate=rnd(cand), n_other_bursts=len(others),
        n_others_as_close_to_reference=int(n_close),
        fraction_as_close=round((1 + n_close) / (1 + len(others)), 3),
        population_median=dict(nz=round(float(np.median([r["nz"] for r in others])), 3),
                               ez=round(float(np.median([r["ez"] for r in others])), 3),
                               rect=round(float(np.median([r["rect"] for r in others])), 3),
                               hf=round(float(np.nanmedian([r["hf"] for r in others])), 3)),
        population_az_hist_20deg=np.histogram([r["az"] for r in others], bins=9, range=(0, 180))[0].tolist(),
        candidate_percentiles=dict(
            nz=round(float(np.mean([r["nz"] <= cand["nz"] for r in others])), 3),
            ez=round(float(np.mean([r["ez"] <= cand["ez"] for r in others])), 3),
            hf=round(float(np.mean([r["hf"] <= cand["hf"] for r in others if np.isfinite(r["hf"])])), 3)))
    (scan.RES / "polar.json").write_text(json.dumps(out, indent=1))
    with open(scan.RES / "kaam_bursts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["start_utc", "dur_s", "zmax", "logN/Z", "logE/Z", "az_deg", "rect", "log_hi/lo", "dist_to_mainshock_T"])
        for r in rows:
            w.writerow([r["start"], r["dur"], r["zmax"], round(r["nz"], 3), round(r["ez"], 3), round(r["az"], 1),
                        round(float(r["rect"]), 3), round(float(r["hf"]), 3), round(r["d_ref"], 2)])
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
