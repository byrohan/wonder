"""Public IMOS hydrophone recordings from the night MH370 was lost.

IMOS (Australia's Integrated Marine Observing System) keeps two archives on its
open data bucket: MH370.zip (Perth Canyon sea-noise logger, 40 km off Rottnest
Island) and Portland_MH370.zip (off Portland, Victoria). Only the recordings
needed are pulled out, with HTTP range requests, so the 566 MB archive is never
downloaded whole.

    python imos.py list            # write results/imos_listing.json
    python imos.py                 # analysis -> results/imos.json, figs/imos_*.png
    python imos.py portland        # a full day of Portland logger 3275 (~190 MB) -> results/imos_portland.json
    python imos.py mainshock       # size check against the Mw 5.1 quake (after repeat.py) -> results/imos_mainshock.json
"""
import datetime as dt
import io
import json
import pathlib
import ssl
import sys
import urllib.request
import zipfile

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data" / "imos"
RES = HERE / "results"
BUCKET = "https://imos-data.s3-ap-southeast-2.amazonaws.com/IMOS/ANMN/Acoustic/"

try:
    import certifi
    CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    CTX = ssl.create_default_context()


class RangeFile(io.RawIOBase):
    """A read-only, seekable view of a remote file, fetched in ranges."""

    def __init__(self, url, block=1 << 20):
        self.url, self.block, self.pos, self.cache = url, block, 0, {}
        req = urllib.request.Request(url, method="HEAD")
        self.size = int(urllib.request.urlopen(req, timeout=60, context=CTX).headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def _block(self, i):
        if i not in self.cache:
            a, b = i * self.block, min((i + 1) * self.block, self.size) - 1
            req = urllib.request.Request(self.url, headers={"Range": f"bytes={a}-{b}"})
            for attempt in range(5):               # a stalled connection is retried
                try:
                    self.cache[i] = urllib.request.urlopen(req, timeout=40, context=CTX).read()
                    break
                except Exception:
                    if attempt == 4:
                        raise
            if len(self.cache) > 64:
                self.cache.pop(next(iter(self.cache)))
        return self.cache[i]

    def read(self, n=-1):
        if n < 0:
            n = self.size - self.pos
        out = bytearray()
        while n > 0 and self.pos < self.size:
            i, o = divmod(self.pos, self.block)
            chunk = self._block(i)[o:o + n]
            out += chunk
            self.pos += len(chunk)
            n -= len(chunk)
        return bytes(out)


def listing(name):
    z = zipfile.ZipFile(RangeFile(BUCKET + name))
    return [dict(name=i.filename, size=i.file_size, compressed=i.compress_size, date=list(i.date_time)) for i in z.infolist()]


LOGGERS = {   # name: (archive, folder, start-time table inside the archive, lat, lon)
    "PC3315": ("MH370.zip", "MH370/3315_PerthCanyon/", "MH370/IMOSFilesLocation3315.txt", -(31 + 52.033 / 60), 115 + 0.068 / 60),
    "PC3376": ("MH370.zip", "MH370/3376_PerthCanyon/", "MH370/IMOSFilesLocation3376.txt", -(31 + 50.530 / 60), 115 + 0.824 / 60),
    "SR3250": ("MH370.zip", "MH370/3250_ScottReef/", "MH370/IMOSFilesLocation3250.txt", -(15 + 29.002 / 60), 121 + 15.060 / 60),
    "PO3274": ("Portland_MH370.zip", "Portland_MH370/3274_Portland/", "Portland_MH370/3274_Portland/rec_times.txt", -(38 + 32.218 / 60), 141 + 14.854 / 60),
    "PO3275": ("Portland_MH370.zip", "Portland_MH370/3275_Portland/", "Portland_MH370/3275_Portland/rec_times.txt", -(38 + 32.546 / 60), 141 + 13.535 / 60),
}
T0, T1 = dt.datetime(2014, 3, 7, 23, 55), dt.datetime(2014, 3, 8, 2, 40)   # recordings fetched
_zips = {}


def archive(name):
    if name not in _zips:
        _zips[name] = zipfile.ZipFile(RangeFile(BUCKET + name))
    return _zips[name]


def start_times(logger):
    """{file name: drift-corrected UTC start} from the table Curtin put in the archive."""
    import re
    zn, folder, table, *_ = LOGGERS[logger]
    f = DATA / (logger + "_times.txt")
    if not f.exists():
        DATA.mkdir(parents=True, exist_ok=True)
        f.write_bytes(archive(zn).read(table))
    out = {}
    for line in f.read_text(errors="replace").splitlines():
        m = re.match(r"\s*([0-9A-Fa-f]{8}\.DAT)\s+(\d{4}-\d\d-\d\d)\s+(\d\d:\d\d:\d\d(?:\.\d+)?)", line)
        if m:
            out[m.group(1).upper()] = dt.datetime.fromisoformat(m.group(2) + "T" + m.group(3))
            continue
        m = re.match(r"\s*([0-9A-Fa-f]{8}\.DAT)\s+(\d\d-[A-Za-z]{3}-\d{4} \d\d:\d\d:\d\d)", line)   # Portland tables
        if m:
            out[m.group(1).upper()] = dt.datetime.strptime(m.group(2), "%d-%b-%Y %H:%M:%S")
    return out


def fetch():
    for logger, (zn, folder, *_rest) in LOGGERS.items():
        (DATA / logger).mkdir(parents=True, exist_ok=True)
        for name, t in sorted(start_times(logger).items(), key=lambda kv: kv[1]):
            f = DATA / logger / name
            if T0 <= t <= T1 and not f.exists():
                f.write_bytes(archive(zn).read(folder + name))
                print(logger, name, t, f.stat().st_size, flush=True)


def portland():
    """How common are bursts like the one at 01:08:02? Every recording of Portland logger 3275 in the archive (8 March, 96 files)."""
    zn, folder, *_ = LOGGERS["PO3275"]
    (DATA / "PO3275").mkdir(parents=True, exist_ok=True)
    for name, t in sorted(start_times("PO3275").items(), key=lambda kv: kv[1]):
        f = DATA / "PO3275" / name
        if not f.exists():
            f.write_bytes(archive(zn).read(folder + name))
    recs = recordings("PO3275", everything=True)
    hours = len(recs) * 307 / 3600
    target = dt.datetime(2014, 3, 8, 1, 8, 2)
    out = dict(recordings=len(recs), hours_of_audio=round(hours, 2), first=str(recs[0][0]), last=str(recs[-1][0]))
    for band in BANDS:
        bs = bursts(recs, band, 6.0, 3)
        mine = [x for x in bs if abs((x["onset"] - target).total_seconds()) <= 3]
        zt = mine[0]["z"] if mine else None
        big = [x for x in bs if zt is not None and x["z"] >= zt]
        rec_with = len({max(t for t, _ in recs if t <= x["onset"]) for x in bs})
        out[band] = dict(bursts_z6_3s=len(bs), per_hour=round(len(bs) / hours, 2), recordings_with_one_or_more=rec_with,
                         fraction_of_recordings_with_one_or_more=round(rec_with / len(recs), 3),
                         the_0108_burst=None if not mine else dict(z=zt, seconds_above=mine[0]["seconds_above"]),
                         bursts_at_least_as_large=len(big), per_hour_at_least_as_large=round(len(big) / hours, 2),
                         chance_in_one_recording_at_least_as_large=round(float(1 - np.exp(-len(big) / hours * 307 / 3600)), 3),
                         by_utc_hour={h: sum(1 for x in bs if x["onset"].hour == h) for h in range(24)},
                         largest=[dict(onset=str(x["onset"]), z=x["z"], seconds_above=x["seconds_above"]) for x in sorted(bs, key=lambda x: -x["z"])[:12]])
    out["four_largest_5_15Hz_bursts"] = portland_compare()
    RES.mkdir(exist_ok=True)
    (RES / "imos_portland.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def portland_compare():
    """Spectra and spectrograms of the day's four largest 5-15 Hz bursts at Portland 3275."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.signal import butter, sosfiltfilt, spectrogram, welch
    import seis
    st = start_times("PO3275")
    events = {"00:52:39": dt.datetime(2014, 3, 8, 0, 52, 39), "01:08:02": dt.datetime(2014, 3, 8, 1, 8, 2),
              "07:08:39": dt.datetime(2014, 3, 8, 7, 8, 39), "18:37:55": dt.datetime(2014, 3, 8, 18, 37, 55)}
    out = {}
    fig, ax = plt.subplots(2, 2, figsize=(12, 6.5), sharey=True)
    for a, (lab, tb) in zip(ax.flat, events.items()):
        name = max((n for n, t in st.items() if t <= tb), key=lambda n: st[n])
        y = low("PO3275", name)
        i = int((tb - st[name]).total_seconds() * FS2)
        i0 = max(0, i - 30 * int(FS2))
        seg = y[i0: i + 40 * int(FS2)]
        f, t, S = spectrogram(seg, fs=FS2, nperseg=256, noverlap=224)
        L = 10 * np.log10(S + 1e-12)
        a.pcolormesh(t - (i - i0) / FS2, f, L, shading="auto", cmap="magma", vmin=np.percentile(L, 30), vmax=np.percentile(L, 99.7))
        a.set_ylim(0, 80)
        a.set_title(f"Portland 3275, seconds from {lab} UTC", fontsize=9)
        fb, Pb = welch(y[i: i + 8 * int(FS2)], fs=FS2, nperseg=400)
        fa, Pa = welch(y[i0: i - 2 * int(FS2)], fs=FS2, nperseg=400)
        r = 10 * np.log10(Pb / Pa)
        w = sosfiltfilt(butter(4, (5, 15), "bandpass", fs=FS2, output="sos"), seg) ** 2
        env = w[: len(w) // 40 * 40].reshape(-1, 40).mean(axis=1)
        out[lab] = dict(dB_over_background={f"{lo}-{hi}Hz": round(float(r[(fb >= lo) & (fb < hi)].mean()), 1)
                                            for lo, hi in ((3, 5), (5, 10), (10, 15), (15, 25), (25, 40), (40, 60))},
                        seconds_10dB_up_5_15Hz=round(float((env > np.median(env) * 10).sum()) * 0.2, 1),
                        seconds_into_recording=round(i / FS2, 1))
    for a in ax[:, 0]:
        a.set_ylabel("Hz")
    fig.tight_layout()
    fig.savefig(HERE / "figs" / "imos_portland_bursts.png", dpi=100)
    lats, lons = seis.arc_points(-40, -12, 0.5)
    PO = LOGGERS["PO3275"]
    dmin = min(seis.dist_km(la, lo, PO[3], PO[4]) for la, lo in zip(lats, lons))
    out["nearest_arc_point_km"] = round(dmin)
    out["earliest_arc_arrival_at_portland_utc"] = str(dt.datetime(2014, 3, 8, 0, 19, 37) + dt.timedelta(seconds=dmin / 1.49))[11:19]
    return out


if __name__ == "__main__" and sys.argv[1:] == ["fetch"]:
    fetch()

BANDS = {"5-15Hz": (5.0, 15.0), "15-60Hz": (15.0, 60.0)}
FS2 = 200.0


def load(logger, name):
    """One recording: 5 text header lines, big-endian uint16 samples, then a text footer."""
    import re
    raw = (DATA / logger / name).read_bytes()
    pos = 0
    for _ in range(5):
        pos = raw.index(b"\n", pos) + 1
    fs = int(re.search(rb"Sample Rate (\d+)", raw[:pos]).group(1))
    end = raw.rindex(b"Record Marker") - 2
    x = np.frombuffer(raw, dtype=">u2", count=(end - pos) // 2, offset=pos).astype(np.float64)
    return fs, x - x.mean()


def low(logger, name):
    """The recording decimated to 200 Hz."""
    from scipy.signal import decimate
    fs, x = load(logger, name)
    assert fs == 6000, fs
    return decimate(decimate(x, 5, ftype="fir"), 6, ftype="fir")


def recordings(logger, everything=False):
    """[(start, {band: z per second, band+'_dB': level per second})] for the recordings of 00:00-02:40 UTC
    (or, with everything=True, for every recording of this logger that has been fetched)."""
    from scipy.signal import butter, sosfiltfilt
    f = DATA / f"lev_{logger}{'_all' if everything else ''}.npz"
    if not f.exists():
        d = {}
        for name, t in sorted(start_times(logger).items(), key=lambda kv: kv[1]):
            if not (DATA / logger / name).exists() or not (everything or T0 <= t <= T1):
                continue
            y = low(logger, name)
            for b, (f0, f1) in BANDS.items():
                e = sosfiltfilt(butter(4, (f0, f1), "bandpass", fs=FS2, output="sos"), y) ** 2
                n = len(e) // int(FS2)
                d[f"{name}|{b}"] = 10 * np.log10(e[:n * int(FS2)].reshape(n, int(FS2)).mean(axis=1) + 1e-30)
        np.savez(f, **d)
    z, st, out = np.load(f), start_times(logger), []
    for name in sorted({k.split("|")[0] for k in z.files}, key=lambda n: st[n]):
        rec = {}
        for b in BANDS:
            lev = z[f"{name}|{b}"].copy()
            lev[:2] = lev[-2:] = np.nan                       # filter edges
            med = np.nanmedian(lev)
            mad = 1.4826 * np.nanmedian(np.abs(lev - med))
            rec[b], rec[b + "_dB"], rec[b + "_mad_dB"] = (lev - med) / mad, lev, float(mad)
        out.append((st[name], rec))
    return out


def bursts(recs, band, thr=5.0, min_bins=2):
    """Runs of seconds at z >= thr (gaps up to 5 s joined): onset, peak time, peak z, seconds above."""
    out = []
    for t0, rec in recs:
        z = np.where(np.isfinite(rec[band]), rec[band], -9)
        idx = np.where(z >= thr)[0]
        groups = []
        for i in idx:
            if groups and i - groups[-1][-1] <= 5:
                groups[-1].append(i)
            else:
                groups.append([i])
        for g in groups:
            if len(g) >= min_bins:
                k = g[int(np.argmax(z[g]))]
                out.append(dict(onset=t0 + dt.timedelta(seconds=int(g[0])), peak=t0 + dt.timedelta(seconds=int(k)),
                                z=round(float(z[k]), 1), seconds_above=len(g), span_s=int(g[-1] - g[0] + 1)))
    return out


# a rough outline of Australia's west and south coasts (lat, lon) used only to drop paths that cross land
LAND = [(-38.4, 141.6), (-35.6, 136.5), (-33.0, 134.3), (-31.6, 131.0), (-32.3, 127.0), (-33.9, 123.5), (-34.2, 120.0),
        (-35.2, 117.9), (-34.5, 115.0), (-33.5, 114.9), (-31.5, 115.4), (-29.0, 114.6), (-26.2, 113.0), (-24.5, 113.2),
        (-22.6, 113.5), (-21.6, 114.0), (-20.5, 115.5), (-19.5, 118.5), (-17.5, 121.8), (-15.5, 123.5), (-14.0, 126.0),
        (-14.0, 142.0), (-38.4, 142.0)]


def crosses_land(lat1, lon1, lat2, lon2):
    from geographiclib.geodesic import Geodesic
    from matplotlib.path import Path
    line = Geodesic.WGS84.InverseLine(lat1, lon1, lat2, lon2)
    pts = [line.Position(s) for s in np.arange(80e3, line.s13, 40e3)]
    return bool(Path([(lo, la) for la, lo in LAND]).contains_points([(q["lon2"], q["lat2"]) for q in pts]).any())


def analyse():
    import seis
    out = {"loggers": {k: dict(lat=round(v[3], 4), lon=round(v[4], 4)) for k, v in LOGGERS.items()}}
    recs = {k: recordings(k) for k in LOGGERS}
    out["recordings"] = {k: dict(n=len(v), first=str(v[0][0]), last=str(v[-1][0]),
                                 seconds_each=int(len(v[0][1]["5-15Hz"])),
                                 z6_in_dB={b: round(6 * float(np.median([r[b + "_mad_dB"] for _, r in v])), 1) for b in BANDS})
                         for k, v in recs.items()}

    # 1. the 01:3x signal that Curtin reported (Perth Canyon 01:33:44, Scott Reef 01:32:49 UTC)
    sig = {}
    for k, (a, b) in {"PC3315": ("01:30", "01:36"), "PC3376": ("01:30", "01:42"), "SR3250": ("01:29", "01:36")}.items():
        w0, w1 = (dt.datetime.fromisoformat("2014-03-08T" + x) for x in (a, b))
        sig[k] = [dict(onset=str(x["onset"]), peak=str(x["peak"]), z=x["z"], seconds_above=x["seconds_above"])
                  for x in bursts(recs[k], "5-15Hz", 4.0) if w0 <= x["onset"] <= w1]
    step = {}
    for k, tp in {"PC3315": dt.datetime(2014, 3, 8, 1, 33, 44), "SR3250": dt.datetime(2014, 3, 8, 1, 32, 49)}.items():
        t0, rec = max(((t, r) for t, r in recs[k] if t <= tp), key=lambda x: x[0])
        i, lev = int((tp - t0).total_seconds()), rec["5-15Hz_dB"]
        med = float(np.nanmedian(lev[:max(i - 10, 20)]))
        rel = lev - med
        first = next((j for j in range(20, len(rel) - 5) if np.nanmean(rel[j:j + 5]) >= 6.0), None)   # first 5 s that average 6 dB up
        step[k] = dict(recording_start=str(t0), published_arrival=str(tp),
                       first_5s_at_6dB_above_prior_median=None if first is None else str(t0 + dt.timedelta(seconds=first)),
                       minus_published_s=None if first is None else round(first - (tp - t0).total_seconds(), 1),
                       mean_dB_rel_median_10s_steps_from_minus60s=[round(float(np.nanmean(rel[j:j + 10])), 1) for j in range(i - 60, min(i + 120, len(rel) - 10), 10)])
    out["signal_0133"] = dict(curtin_published={"PerthCanyon(RCS)": "01:33:44", "ScottReef": "01:32:49", "HA01": "01:34:50"},
                              bursts_5_15Hz_z4=sig, level_step_5_15Hz=step)

    # 2. every burst in the night, as the false-alarm background
    out["bursts_per_hour"] = {k: {b: round(len(bursts(v, b, 6.0, 3)) / (len(v) * 300 / 3600), 1) for b in BANDS} for k, v in recs.items()}

    # 3. the 7th arc: was a recorder listening when sound from an impact would have arrived, and what did it hear?
    lats, lons = seis.arc_points(-40, -12, 0.25)
    imp0, imp1 = dt.datetime(2014, 3, 8, 0, 19, 37), dt.datetime(2014, 3, 8, 0, 22, 37)
    cmin, cmax = 1.475, 1.490
    rows, per = [], {k: [] for k in LOGGERS}
    for la, lo in zip(lats, lons):
        row = dict(lat=round(float(la), 2), lon=round(float(lo), 2))
        for k, v in LOGGERS.items():
            d = seis.dist_km(la, lo, v[3], v[4])
            a, b = imp0 + dt.timedelta(seconds=d / cmax), imp1 + dt.timedelta(seconds=d / cmin)
            blocked = crosses_land(v[3], v[4], float(la), float(lo))
            cov, zmax = 0.0, {bn: None for bn in BANDS}
            for t0, rec in recs[k]:
                n = len(rec["5-15Hz"])
                i0, i1 = max(2, int((a - t0).total_seconds())), min(n - 2, int((b - t0).total_seconds()) + 1)
                if i1 > i0:
                    cov += (i1 - i0) / (b - a).total_seconds()
                    for bn in BANDS:
                        m = float(np.nanmax(rec[bn][i0:i1]))
                        zmax[bn] = m if zmax[bn] is None else max(zmax[bn], m)
            row[k] = dict(dist_km=round(d), window=[str(a)[11:19], str(b)[11:19]], coverage=round(min(cov, 1.0), 2), blocked=blocked,
                          zmax={bn: (None if x is None else round(x, 1)) for bn, x in zmax.items()})
            per[k].append((float(la), min(cov, 1.0), blocked, zmax))
        rows.append(row)
    out["arc_scan"] = dict(impact_window_utc=[str(imp0), str(imp1)], sound_speed_km_s=[cmin, cmax], rows=rows)
    summ = {}
    for k, v in per.items():
        ok = [(la, c, z) for la, c, bl, z in v if not bl]
        full = [la for la, c, z in ok if c >= 0.99]
        part = [la for la, c, z in ok if 0 < c < 0.99]
        summ[k] = dict(arc_points=len(v), path_clear=len(ok), fully_covered=len(full), partly_covered=len(part),
                       fully_covered_lats=_ranges(full),
                       max_z_any_covered={bn: max([z[bn] for la, c, z in ok if c > 0 and z[bn] is not None], default=None) for bn in BANDS})
    any_full = sum(1 for i in range(len(lats)) if any(per[k][i][1] >= 0.99 and not per[k][i][2] for k in LOGGERS))
    any_part = sum(1 for i in range(len(lats)) if any(per[k][i][1] > 0 and not per[k][i][2] for k in LOGGERS))
    none = [float(lats[i]) for i in range(len(lats)) if not any(per[k][i][1] > 0 and not per[k][i][2] for k in LOGGERS)]
    out["arc_summary"] = dict(per_logger=summ, arc_points=len(lats), fully_covered_by_any=any_full, at_least_partly_covered=any_part,
                              not_covered_lats=_ranges(none))
    # bursts inside any covered arrival window, with the arc latitudes they would map to
    hits = []
    for k, v in LOGGERS.items():
        for bn in BANDS:
            for x in bursts(recs[k], bn, 6.0, 3):
                la_hit = [r["lat"] for r in rows if not r[k]["blocked"] and r[k]["window"][0] <= str(x["onset"])[11:19] <= r[k]["window"][1]]
                if la_hit:
                    hits.append(dict(logger=k, band=bn, onset=str(x["onset"]), z=x["z"], seconds_above=x["seconds_above"],
                                     arc_lats=[min(la_hit), max(la_hit)]))
    out["bursts_in_arc_windows"] = hits
    # for each such burst: if it came from the arc, were the other recorders running when it would have reached them?
    comp = []
    for h in hits:
        if h["band"] != "5-15Hz":
            continue
        L, tb = LOGGERS[h["logger"]], dt.datetime.fromisoformat(h["onset"])
        for la, lo in zip(lats, lons):
            if not (h["arc_lats"][0] <= la <= h["arc_lats"][1]) or (la * 2) % 1:
                continue
            row = dict(burst=f"{h['logger']} {h['onset'][11:19]}", arc_lat=float(la))
            t_imp = tb - dt.timedelta(seconds=seis.dist_km(la, lo, L[3], L[4]) / 1.4825)
            row["impact_utc"] = str(t_imp)[11:19]
            for k, v in LOGGERS.items():
                if k[:2] == h["logger"][:2]:
                    continue
                ta = t_imp + dt.timedelta(seconds=seis.dist_km(la, lo, v[3], v[4]) / 1.4825)
                state = "not recording"
                for t0, rec in recs[k]:
                    i = int((ta - t0).total_seconds())
                    if 12 <= i < len(rec["5-15Hz"]) - 12:
                        state = f"recording, max z {float(np.nanmax(rec['5-15Hz'][i - 10:i + 11])):.1f}"
                row[k] = f"{str(ta)[11:19]} {state}" + (" (path crosses land)" if crosses_land(v[3], v[4], float(la), float(lo)) else "")
            comp.append(row)
    out["companion_check"] = comp
    n_po = sum(len(recs[k]) for k in ("PO3274", "PO3275"))
    rate = sum(len(bursts(recs[k], "5-15Hz", 6.0, 3)) for k in ("PO3274", "PO3275")) / (n_po * 307 / 3600)
    out["portland_background"] = dict(bursts_per_hour_5_15Hz=round(rate, 2), recordings=n_po,
                                      chance_of_one_or_more_in_a_307s_recording=round(float(1 - np.exp(-rate * 307 / 3600)), 3))
    RES.mkdir(exist_ok=True)
    (RES / "imos.json").write_text(json.dumps(out, indent=1))
    return out, recs


def _ranges(lats, step=0.25):
    lats, out = sorted(lats), []
    for la in lats:
        if out and abs(la - out[-1][1]) <= step * 1.01:
            out[-1][1] = la
        else:
            out.append([la, la])
    return out


def figure(recs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.signal import butter, sosfiltfilt
    picks = {"PC3315": dt.datetime(2014, 3, 8, 1, 33, 44), "SR3250": dt.datetime(2014, 3, 8, 1, 32, 49)}
    fig, ax = plt.subplots(2, 1, figsize=(11, 5.5))
    for a, (k, tp) in zip(ax, picks.items()):
        st = start_times(k)
        name = max((n for n, t in st.items() if t <= tp), key=lambda n: st[n])
        y = sosfiltfilt(butter(4, (5, 15), "bandpass", fs=FS2, output="sos"), low(k, name))
        t = np.arange(len(y)) / FS2
        a.plot(t, y, lw=0.4, color="k")
        a.axvline((tp - st[name]).total_seconds(), color="r", lw=1)
        a.set_ylabel(k, fontsize=9)
        a.set_title(f"{k}: recording from {st[name]} UTC, 5-15 Hz (red: arrival time published by Curtin, {tp:%H:%M:%S})", fontsize=9)
    ax[1].set_xlabel("seconds from start of recording")
    fig.tight_layout()
    fig.savefig(HERE / "figs" / "imos_signal.png", dpi=110)


if __name__ == "__main__" and sys.argv[1:] == ["list"]:
    out = {n: listing(n) for n in ("MH370.zip", "Portland_MH370.zip")}
    RES.mkdir(exist_ok=True)
    (RES / "imos_listing.json").write_text(json.dumps(out, indent=0))
    for n, rows in out.items():
        print(n, len(rows), "entries,", round(sum(r["size"] for r in rows) / 1e6), "MB uncompressed")
        for r in rows[:12] + rows[-4:]:
            print("   ", r["name"], r["size"], r["date"])


if __name__ == "__main__" and not sys.argv[1:]:
    fetch()
    o, r = analyse()
    figure(r)
    print(json.dumps({k: v for k, v in o.items() if k not in ("arc_scan", "companion_check")}, indent=1))

def mainshock():
    """Is the Maldives burst the right size? The Mw 5.1 Carlsberg Ridge quake of 7 March 2014 as a yardstick.

    Its T phase was recorded by Perth Canyon logger 3376 (recording from about 08:50:04 UTC) and by the
    Maldives seismometer KAAM. If the 01:33:44 signal at Perth Canyon and the 00:30:07 burst at KAAM are the
    same event, the quake must outshine it by the same factor at both places.
    """
    from scipy.signal import butter, sosfiltfilt
    (DATA / "PC3376_0307").mkdir(parents=True, exist_ok=True)
    f = DATA / "PC3376_0307" / "5319882A.DAT"
    if not f.exists():
        f.write_bytes(urllib.request.urlopen(BUCKET + "PAPCA/3376/20140307/raw/5319882A.DAT", timeout=300, context=CTX).read())

    def power(logger, name):
        e = sosfiltfilt(butter(4, (5, 15), "bandpass", fs=FS2, output="sos"), low(logger, name)) ** 2
        n = len(e) // int(FS2)
        p = e[:n * int(FS2)].reshape(n, int(FS2)).mean(axis=1)[2:-2]
        return p, np.convolve(p, np.ones(10) / 10, mode="valid")

    out = {}
    p, sm = power("PC3376_0307", "5319882A.DAT")
    k = int(np.argmax(sm))
    bg = float(np.median(p[:60]))
    start = dt.datetime(2014, 3, 7, 8, 49, 46) + dt.timedelta(seconds=18)       # file-name clock + the 18 s offset this logger has on 8 March
    out["mw51_at_perth_canyon_3376"] = dict(recording_start_utc_approx=str(start), peak_10s_window_starts_s=k + 2,
                                            peak_utc_approx=str(start + dt.timedelta(seconds=k + 2 + 5)),
                                            peak_over_background_dB=round(10 * float(np.log10(sm[k] / bg)), 1),
                                            dB_rel_background_20s_steps=[round(10 * float(np.log10(p[j:j + 20].mean() / bg)), 1) for j in range(0, len(p) - 20, 20)])
    st = start_times("PC3315")
    name = max((n for n, t in st.items() if t <= dt.datetime(2014, 3, 8, 1, 33, 44)), key=lambda n: st[n])
    q, sq = power("PC3315", name)
    i = int((dt.datetime(2014, 3, 8, 1, 33, 44) - st[name]).total_seconds()) - 2
    k2 = i - 15 + int(np.argmax(sq[i - 15:i + 15]))
    bg2 = float(np.median(q[:i - 20]))
    out["signal_0133_at_perth_canyon_3315"] = dict(peak_utc=str(st[name] + dt.timedelta(seconds=k2 + 2 + 5)),
                                                   peak_over_background_dB=round(10 * float(np.log10(sq[k2] / bg2)), 1))
    # same units: identical gain settings; hydrophone sensitivities -196.0 (3376) and -197.8 (3315) dB re V^2/uPa^2
    ex1 = (sm[k] - bg) / 10 ** (-19.60)
    ex2 = (sq[k2] - bg2) / 10 ** (-19.78)
    ratio_h = float(ex1 / ex2)
    out["hydrophone_ratio_mw51_over_0133_signal"] = dict(power=round(ratio_h, 1), dB=round(10 * float(np.log10(ratio_h)), 1))
    rep = json.loads((RES / "repeat.json").read_text())
    rk = next(v for k_, v in rep.items() if k_.startswith("2014-03-07"))["kaam_T_peak_power_over_2014_burst"]
    out["kaam_ratio_mw51_over_burst"] = dict(power=rk, dB=round(10 * float(np.log10(rk)), 1), source="results/repeat.json")
    out["difference_dB_kaam_minus_hydrophone"] = round(10 * float(np.log10(rk / ratio_h)), 1)
    out["hydrophone_minus_ha01_pick_s"] = dict(
        mw51=round((dt.datetime(2014, 3, 7, 8, 52, 48, 200000) - (start + dt.timedelta(seconds=k + 2 + 5))).total_seconds(), 1),
        signal_2014=66.0, note="HA01: mean IDC pick 08:52:48.2 for the quake, 01:34:50 (Curtin) for the signal; Perth Canyon: 10 s peak and 01:33:44")
    # The Perth Canyon null on the arc, in the same currency: how far below the Mw 5.1 quake's T phase
    # is the z = 6 detection level of logger 3376 during the hours the arc scan uses?
    st76 = start_times("PC3376")
    lev = []
    for nm, t in sorted(st76.items(), key=lambda kv: kv[1]):
        if T0 <= t <= T1 and (DATA / "PC3376" / nm).exists():
            pp, ss = power("PC3376", nm)
            lg = np.log10(ss)
            mad = 1.4826 * np.median(np.abs(lg - np.median(lg)))
            lev.append((10 ** (np.median(lg) + 6 * mad) - np.median(pp)) / 10 ** (-19.60))
    if lev:
        below = [10 * float(np.log10(ex1 / max(lev))), 10 * float(np.log10(ex1 / min(lev)))]
        out["perth_canyon_3376_z6_threshold_vs_mw51"] = dict(
            recordings=len(lev), dB_below_mw51_T_phase=[round(below[0], 1), round(below[1], 1)],
            equivalent_ridge_quake_magnitude_if_T_energy_scales_with_moment=[round(5.1 - below[1] / 15, 1), round(5.1 - below[0] / 15, 1)],
            equivalent_if_T_amplitude_scales_with_magnitude=[round(5.1 - below[1] / 20, 1), round(5.1 - below[0] / 20, 1)],
            note="for a source 6,200 km away; an arc source 1,500-4,000 km away gains 2-6 dB from cylindrical spreading")
    out["same_band_comparison"] = same_band()
    (RES / "imos_mainshock.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def same_band():
    """The quake-to-signal power ratio at KAAM and at Perth Canyon, measured in the same frequency bands."""
    from obspy import read
    from scipy.signal import butter, sosfiltfilt
    import repeat

    def kaam_power(t0, t1, band):
        st = read(str(repeat.fetch(t0, t1)))
        st.merge(fill_value=0)
        tr = st[0]
        tr.detrend("demean")
        tr.filter("bandpass", freqmin=band[0], freqmax=band[1], corners=4, zerophase=True)
        fs = int(round(tr.stats.sampling_rate))
        n = len(tr.data) // fs
        p = (tr.data[:n * fs].astype(float) ** 2).reshape(n, fs).mean(axis=1)
        return tr.stats.starttime.datetime, p, np.convolve(p, np.ones(10) / 10, mode="same")

    def hyd_power(logger, name, band):
        e = sosfiltfilt(butter(4, band, "bandpass", fs=FS2, output="sos"), low(logger, name)) ** 2
        n = len(e) // int(FS2)
        p = e[:n * int(FS2)].reshape(n, int(FS2)).mean(axis=1)[2:-2]
        return p, np.convolve(p, np.ones(10) / 10, mode="valid")

    out = {}
    st = start_times("PC3315")
    name = max((n for n, t in st.items() if t <= dt.datetime(2014, 3, 8, 1, 33, 44)), key=lambda n: st[n])
    for band in ((2, 8), (3, 9), (5, 9)):
        s, p, sm = kaam_power(dt.datetime(2014, 3, 7, 7, 10, 39), dt.datetime(2014, 3, 7, 8, 25, 39), band)
        k = int((dt.datetime(2014, 3, 7, 7, 48, 58) - s).total_seconds())
        kk = k - 40 + int(np.argmax(sm[k - 40:k + 40]))
        s2, p2, sm2 = kaam_power(dt.datetime(2014, 3, 7, 23, 30), dt.datetime(2014, 3, 8, 1, 30), band)
        j = int((dt.datetime(2014, 3, 8, 0, 30, 7) - s2).total_seconds())
        jj = j - 8 + int(np.argmax(sm2[j - 8:j + 8]))
        rk = (sm[kk] - np.median(p)) / (sm2[jj] - np.median(p2))
        lp = np.log10(sm2 + 1e-30)
        zb = (lp[jj] - np.median(lp)) / (1.4826 * np.median(np.abs(lp - np.median(lp))))
        hp, hs = hyd_power("PC3376_0307", "5319882A.DAT", band)
        exh = (hs.max() - np.median(hp[:60])) / 10 ** (-19.60)
        q, sq = hyd_power("PC3315", name, band)
        i = int((dt.datetime(2014, 3, 8, 1, 33, 44) - st[name]).total_seconds()) - 2
        k2 = i - 15 + int(np.argmax(sq[i - 15:i + 15]))
        bg = np.median(q[:i - 20])
        rh = exh / ((sq[k2] - bg) / 10 ** (-19.78))
        out[f"{band[0]}-{band[1]}Hz"] = dict(kaam_ratio_dB=round(10 * float(np.log10(rk)), 1), kaam_burst_z=round(float(zb), 1),
                                             hydrophone_ratio_dB=round(10 * float(np.log10(rh)), 1),
                                             hydrophone_0133_peak_over_bg_dB=round(10 * float(np.log10(sq[k2] / bg)), 1),
                                             kaam_minus_hydrophone_dB=round(10 * float(np.log10(rk / rh)), 1))
    return out


SITES = {"Site 1 strip centre (R38)": (-34.867, 92.542),
         "blank near Go Phoenix Z2L6": (-33.8739, 94.4541),
         "southern sonar blank": (-37.94, 87.83)}


def sites():
    """For the seabed sites other agents flagged: which public recorder was listening when sound from an
    impact there (00:19:37-00:22:37 UTC, 1.475-1.490 km/s) would have arrived, and what it heard."""
    import seis
    recs = {k: recordings(k) for k in LOGGERS}
    imp0, imp1 = dt.datetime(2014, 3, 8, 0, 19, 37), dt.datetime(2014, 3, 8, 0, 22, 37)
    out = {}
    for name, (la, lo) in SITES.items():
        row = {}
        for k, v in LOGGERS.items():
            d = seis.dist_km(la, lo, v[3], v[4])
            a, b = imp0 + dt.timedelta(seconds=d / 1.490), imp1 + dt.timedelta(seconds=d / 1.475)
            cov, zmax = 0.0, None
            for t0, rec in recs[k]:
                n = len(rec["5-15Hz"])
                i0, i1 = max(2, int((a - t0).total_seconds())), min(n - 2, int((b - t0).total_seconds()) + 1)
                if i1 > i0:
                    cov += (i1 - i0) / (b - a).total_seconds()
                    m = float(np.nanmax(rec["5-15Hz"][i0:i1]))
                    zmax = m if zmax is None else max(zmax, m)
            row[k] = dict(dist_km=round(d), arrival_window_utc=[str(a)[11:19], str(b)[11:19]], fraction_recorded=round(min(cov, 1.0), 2),
                          path_crosses_land=bool(crosses_land(v[3], v[4], la, lo)), max_z_5_15Hz=None if zmax is None else round(zmax, 1))
        out[name] = dict(lat=la, lon=lo, loggers=row)
    (RES / "imos_sites.json").write_text(json.dumps(out, indent=1))
    for name, r in out.items():
        print(name)
        for k, x in r["loggers"].items():
            print("   ", k, x)


def alt():
    """Arc coverage under other assumptions, with the two Perth Canyon loggers (3 km apart, staggered
    schedules) treated as one receiver. For each arc point: the fraction of the arrival window during which
    at least one of them was recording, and the largest 1 s excursion either heard."""
    import seis
    recs = {k: recordings(k) for k in ("PC3315", "PC3376")}
    lats, lons = seis.arc_points(-40, -12, 0.25)
    cases = {"impact 00:19:37-00:21:06 (before the missed log-on), 1.475-1.490 km/s": ((0, 19, 37), (0, 21, 6), 1.475, 1.490),
             "impact 00:19:37-00:22:37, 1.475-1.490 km/s (as in the main scan)": ((0, 19, 37), (0, 22, 37), 1.475, 1.490),
             "impact 00:19:29-00:25:00, 1.470-1.500 km/s (generous)": ((0, 19, 29), (0, 25, 0), 1.470, 1.500)}
    out = {}
    for name, (h0, h1, cmin, cmax) in cases.items():
        imp0, imp1 = dt.datetime(2014, 3, 8, *h0), dt.datetime(2014, 3, 8, *h1)
        full, part, none, zs = [], [], [], []
        for la, lo in zip(lats, lons):
            d = seis.dist_km(la, lo, LOGGERS["PC3315"][3], LOGGERS["PC3315"][4])
            a, b = imp0 + dt.timedelta(seconds=d / cmax), imp1 + dt.timedelta(seconds=d / cmin)
            n = int((b - a).total_seconds())
            cov, zmax = np.zeros(n, bool), None
            for k in recs:
                for t0, rec in recs[k]:
                    m = len(rec["5-15Hz"])
                    i0, i1 = max(2, int((a - t0).total_seconds())), min(m - 2, int((b - t0).total_seconds()) + 1)
                    if i1 > i0:
                        j0 = int((t0 - a).total_seconds()) + i0
                        cov[max(0, j0):max(0, j0 + i1 - i0)] = True
                        z = float(np.nanmax(rec["5-15Hz"][i0:i1]))
                        zmax = z if zmax is None else max(zmax, z)
            f = float(cov.mean())
            (full if f >= 0.95 else part if f > 0 else none).append(float(la))
            if f >= 0.95:
                zs.append(zmax)
        out[name] = dict(arc_points=len(lats), covered_95pct_or_more=len(full), partly=len(part), not_at_all=len(none),
                         covered_lats=_ranges(full), not_covered_lats=_ranges(none),
                         max_z_5_15Hz_on_covered_points=round(max(zs), 1) if zs else None)
    (RES / "imos_alt.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def alt_figure():
    """Map of the 7th arc coloured by whether the Perth Canyon pair was recording when its sound would arrive."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seis
    d = json.loads((RES / "imos_alt.json").read_text())
    case = next(v for k, v in d.items() if "00:21:06" in k)
    lats, lons = seis.arc_points(-40, -12, 0.25)

    def inside(la, ranges):
        return any(a - 1e-6 <= la <= b + 1e-6 for a, b in ranges)

    col = ["#1a9641" if inside(la, case["covered_lats"]) else "#d7191c" if inside(la, case["not_covered_lats"]) else "#bdbdbd" for la in lats]
    fig, ax = plt.subplots(figsize=(7.5, 7))
    ax.scatter(lons, lats, c=col, s=28, zorder=3)
    for name, (la, lo) in SITES.items():
        ax.plot(lo, la, marker="*", ms=13, mfc="none", mec="k", zorder=4)
        ax.annotate(name, (lo, la), xytext=(-8, 0), textcoords="offset points", fontsize=8, ha="right", va="center")
    for k in ("PC3315", "SR3250", "PO3275"):
        v = LOGGERS[k]
        ax.plot(v[4], v[3], marker="^", ms=9, color="#2b83ba", zorder=4)
        ax.annotate({"PC3315": "Perth Canyon (2 loggers)", "SR3250": "Scott Reef", "PO3275": "Portland"}[k], (v[4], v[3]),
                    xytext=(0, 8), textcoords="offset points", fontsize=8, ha="center")
    ax.plot(114.1539, -34.8929, marker="s", ms=7, color="k")
    ax.annotate("HA01 (not public)", (114.1539, -34.8929), xytext=(0, -13), textcoords="offset points", fontsize=8, ha="center")
    for c, lab in (("#1a9641", "recorded for the whole arrival window: silent (z <= 3.6)"), ("#bdbdbd", "recorded for part of it"),
                   ("#d7191c", "not recorded at all")):
        ax.scatter([], [], c=c, s=28, label=lab)
    ax.legend(loc="upper right", fontsize=8, title="7th arc as heard at Perth Canyon, impact 00:19:37-00:21:06 UTC", title_fontsize=8)
    ax.set_xlabel("longitude E"), ax.set_ylabel("latitude")
    ax.set_xlim(66, 145), ax.set_ylim(-42, -3)
    ax.grid(alpha=0.3)
    ax.set_title("Where the public hydrophones were listening on 8 March 2014", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "figs" / "imos_coverage.png", dpi=110)


if __name__ == "__main__" and sys.argv[1:] == ["alt"]:
    alt()
    alt_figure()

if __name__ == "__main__" and sys.argv[1:] == ["sites"]:
    sites()

if __name__ == "__main__" and sys.argv[1:] == ["portland"]:
    portland()

if __name__ == "__main__" and sys.argv[1:] == ["mainshock"]:
    mainshock()
