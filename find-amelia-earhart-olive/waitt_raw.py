#!/usr/bin/env python3
"""Look at a spot on the seabed in the Waitt expedition's raw side-scan records.

The 1 m mosaics (waitt_scan.py) are a reduced product. The raw records of the same survey are public too:
13,817 EdgeTech JSF files of ten minutes each, 380 GB in all (MGDS data sets 14326 for cruise SJ0901 and
14327 for SJ0902, Waitt, Rissolo and Dessner, CC BY-NC-SA 3.0 US). A ping every 0.9 s (about 1.6 m along the
track) holds 10,056 samples per side at 6 cm of slant range, out to 600 m: sixteen times finer across the
track than the mosaic. That is too much to fetch whole, so this script fetches only the files whose track
passes a given spot and draws the spot from each pass.

  python3 waitt_raw.py near E N            list the raw files passing within 700 m of UTM zone 1N (E, N)
  python3 waitt_raw.py view E N out.png    fetch them (about 22 MB each) and draw 300 m x 300 m around the spot

The position of a ping is the vehicle's own navigation as recorded in the file; the mosaics were made with
reprocessed navigation, so a feature can sit tens of metres from where the mosaic has it.
"""
import glob
import gzip
import io
import os
import struct
import sys
import tarfile
import time
import xml.etree.ElementTree as ET

import numpy as np
import requests
from pyproj import Transformer

H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "data", "mgds")
J = os.path.join(D, "jsf")
SETS = (14326, 14327)
LIST = "https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=%d"
GET = "https://api.marine-geo.org/services/download/download_accept.php"
UA = {"User-Agent": "research-script/1.0"}
TO_UTM = Transformer.from_crs("EPSG:4326", "EPSG:32601", always_xy=True)


def segments():
    """Every raw file with a start and a stop position: uid, name, x0, y0, x1, y1 (UTM 1N), start time, bytes, dive."""
    out = []
    for u in SETS:
        p = os.path.join(D, "files_%d.xml" % u)
        if not os.path.exists(p):
            os.makedirs(D, exist_ok=True)
            r = requests.get(LIST % u, headers=UA, timeout=300)
            r.raise_for_status()
            open(p, "wb").write(r.content)
            time.sleep(2)
        for f in ET.parse(p).getroot().iter("file"):
            a, b = f.find("metadata/start").attrib, f.find("metadata/stop").attrib
            try:
                x0, y0 = TO_UTM.transform(float(a["lon"]), float(a["lat"]))
                x1, y1 = TO_UTM.transform(float(b["lon"]), float(b["lat"]))
            except (KeyError, ValueError):
                continue
            ev = f.find("metadata/related_events/event")
            out.append(dict(uid=int(f.attrib["data_uid"]), name=f.find("file_info/file_name").text.strip(), x0=x0, y0=y0, x1=x1, y1=y1,
                            start=a.get("date", ""), bytes=int(f.find("file_info").attrib["data_file_size"]),
                            dive=ev.attrib.get("name", "") if ev is not None else "", cruise=f.attrib.get("entry_id", "")))
    return out


def near(e, n, reach=700.0, segs=None):
    segs = segs or segments()
    S = np.array([[s["x0"], s["y0"], s["x1"], s["y1"]] for s in segs])
    d = S[:, 2:] - S[:, :2]
    length = np.hypot(d[:, 0], d[:, 1])
    t = np.clip(((e - S[:, 0]) * d[:, 0] + (n - S[:, 1]) * d[:, 1]) / np.maximum(length ** 2, 1.0), 0, 1)
    dist = np.hypot(S[:, 0] + t * d[:, 0] - e, S[:, 1] + t * d[:, 1] - n)
    ok = (dist < reach) & (length < 2500) & (length > 50)          # a few listings have wild positions
    return [dict(segs[i], dist=float(dist[i])) for i in np.argsort(dist) if ok[i]]


def path_of(s):
    return os.path.join(J, "%s_%s.gz" % (s["cruise"], s["name"]))


def fetch(found):
    os.makedirs(J, exist_ok=True)
    todo = [s for s in found if not os.path.exists(path_of(s))]
    for i in range(0, len(todo), 4):
        batch = todo[i:i + 4]
        r = requests.post(GET, headers=UA, timeout=1800, data=dict(purpose="Research", client="DataLink", force_download="1",
                                                                   data_uids=",".join(str(s["uid"]) for s in batch)))
        r.raise_for_status()
        with tarfile.open(fileobj=io.BytesIO(r.content)) as t:
            for m in t:
                for s in batch:
                    if m.isfile() and m.name.endswith("%s/%s.gz" % (s["cruise"], s["name"])):
                        open(path_of(s), "wb").write(t.extractfile(m).read())
        time.sleep(2)
    return [s for s in found if os.path.exists(path_of(s))]


def read_jsf(path):
    """Pings of the side-scan subsystem: per channel (0 port, 1 starboard) a dict of arrays."""
    b = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    ch = {0: [], 1: []}
    i = 0
    while i + 16 <= len(b):
        mark, _, _, mtype, _, sub, chan, _, _, n = struct.unpack_from("<HBBHBBBBHI", b, i)
        if mark != 0x1601:
            break
        if mtype == 80 and chan in ch:
            h = i + 16
            fmt = struct.unpack_from("<h", b, h + 34)[0]
            x, y, units = struct.unpack_from("<iih", b, h + 80)
            ns, si = struct.unpack_from("<HI", b, h + 114)
            alt = struct.unpack_from("<i", b, h + 144)[0]
            wf = struct.unpack_from("<h", b, h + 168)[0]
            hdg = struct.unpack_from("<h", b, h + 172)[0]
            t = struct.unpack_from("<i", b, h)[0]
            if fmt == 0 and units == 2 and 240 + 2 * ns <= n:
                ch[chan].append((t, x / 600000.0, y / 600000.0, hdg / 100.0, alt / 1000.0, si * 1e-9, wf,
                                 np.frombuffer(b, "<u2", ns, h + 240)))
        i += 16 + n
    out = {}
    for c, rows in ch.items():
        if not rows:
            continue
        ns = min(len(r[7]) for r in rows)
        x, y = TO_UTM.transform(np.array([r[1] for r in rows]), np.array([r[2] for r in rows]))
        out[c] = dict(t=np.array([r[0] for r in rows]), x=x, y=y, hdg=np.array([r[3] for r in rows]), alt=np.array([r[4] for r in rows]),
                      dt=rows[0][5], amp=np.stack([r[7][:ns].astype(np.float32) * 2.0 ** -r[6] for r in rows]))
    return out


def patch(rec, e, n, half=150.0, step=0.5, c_sound=1500.0):
    """The seabed around (e, n) as one pass saw it: rows are pings, columns ground range in `step` metres,
    each the mean of the samples that fall in it, divided by the typical return at that range.
    Returns None when the spot is not on this pass."""
    best = None
    for c, r in rec.items():
        # course made good, smoothed: the vehicle's heading can differ from its track in a current
        k = 15
        dx = np.gradient(np.convolve(r["x"], np.ones(k) / k, "same"))
        dy = np.gradient(np.convolve(r["y"], np.ones(k) / k, "same"))
        norm = np.maximum(np.hypot(dx, dy), 1e-6)
        ux, uy = dx / norm, dy / norm
        along = (e - r["x"]) * ux + (n - r["y"]) * uy
        across = (e - r["x"]) * uy - (n - r["y"]) * ux              # positive to starboard
        j = int(np.argmin(np.abs(along[k:-k]))) + k
        if abs(along[j]) > 5.0:
            continue
        side = 1 if across[j] > 0 else 0
        if side != c:
            continue
        g0 = abs(across[j])
        spacing = float(np.median(np.hypot(np.diff(r["x"]), np.diff(r["y"]))))
        m = int(half / max(spacing, 0.3))
        rows = np.arange(max(j - m, 0), min(j + m + 1, len(r["x"])))
        g = np.arange(max(g0 - half, 0.0), g0 + half, step)
        img = np.full((len(rows), len(g)), np.nan, np.float32)
        ds = c_sound / 2.0 * r["dt"]
        for a, p in enumerate(rows):
            edges = np.hypot(np.append(g, g[-1] + step), r["alt"][p]) / ds
            csum = np.concatenate([[0.0], np.cumsum(r["amp"][p], dtype=np.float64)])
            lo = np.clip(edges[:-1].astype(int), 0, len(csum) - 1)
            hi = np.clip(np.maximum(edges[1:].astype(int), lo + 1), 0, len(csum) - 1)
            ok = hi > lo
            img[a, ok] = (csum[hi[ok]] - csum[lo[ok]]) / (hi[ok] - lo[ok])
        img /= np.maximum(np.nanmedian(img, axis=0, keepdims=True), 1e-6)
        cand = dict(img=img, ground_range=g0, side="starboard" if c else "port", alt=float(r["alt"][j]), ping_spacing=spacing,
                    row0=j - rows[0], time=int(r["t"][j]), step=step, g_first=float(g[0]))
        if best is None or g0 < best["ground_range"]:
            best = cand
    return best


BEAM = 0.011               # radians: along-track width of the 120 kHz beam, about 0.64 degrees (EdgeTech's figure for this class of sonar)


def measure(p, half=None, search=60.0):
    """The strongest compact return within `search` metres of the spot in one pass: where it is, how many
    times the floor, its length along the track (less the beam's width at that range) and width across it,
    and the height its shadow implies over a flat floor (the longest shadow thrown by any of its pings)."""
    from scipy import ndimage
    img, step, sp = p["img"], p["step"], p["ping_spacing"]
    f = np.where(np.isfinite(img), img, 1.0)
    sm = ndimage.uniform_filter(f, size=(max(int(round(5.0 / sp)), 1), max(int(4.0 / step), 1)))     # about 5 m along by 4 m across
    rows = (np.arange(img.shape[0]) - p["row0"]) * sp
    cols = np.arange(img.shape[1]) * step + p["g_first"] - p["ground_range"]
    win = (np.abs(rows)[:, None] <= search) & (np.abs(cols)[None, :] <= search) & np.isfinite(img)
    if not win.any():
        return None
    j, i = np.unravel_index(np.argmax(np.where(win, sm, -1)), sm.shape)
    peak = float(sm[j, i])
    out = dict(peak=peak, along=float(rows[j]), across=float(cols[i]), length=0.0, width=0.0, shadow=0.0, height=0.0, pings=0, j=int(j), i=int(i))
    fine = ndimage.uniform_filter1d(f, size=max(int(1.0 / step), 1), axis=1)                          # 1 m across, single pings
    mask = fine > max(2.0, 0.3 * peak)
    lab, _ = ndimage.label(ndimage.binary_dilation(mask, structure=np.ones((3, int(3.0 / step) | 1), bool)))
    k = lab[j, i]
    if k == 0:
        return out
    obj = mask & (lab == k)
    ys = np.nonzero(obj.any(1))[0]
    if len(ys) == 0:
        return out
    rng = p["ground_range"] + cols[i]
    low = ndimage.uniform_filter1d(f, size=max(int(1.5 / step), 1), axis=1) < 0.6
    best, widths = 0.0, []
    for y in ys:
        xs = np.nonzero(obj[y])[0]
        widths.append((xs.max() - xs.min() + 1) * step)
        far = xs.max()
        seg = low[y, far + 1:far + 1 + int(120 / step)]
        start = int(np.argmax(seg[:int(2.0 / step)])) if seg[:int(2.0 / step)].any() else None       # the shadow starts within 2 m of the far edge
        if start is None:
            continue
        rest = seg[start:]
        run = int(np.argmax(~rest)) if (~rest).any() else len(rest)
        best = max(best, (start + run) * step)
    r_far = p["g_first"] + np.nonzero(obj.any(0))[0].max() * step
    out.update(length=float(max(len(ys) * sp - BEAM * rng, sp)), width=float(np.median(widths)), shadow=float(best),
               height=float(best * p["alt"] / (r_far + best)) if best > 0 else 0.0, pings=int(len(ys)))
    return out


def view(e, n, out, half=150.0, title="", zoom=40.0):
    """Draw the spot from every pass that holds it: the whole neighbourhood above, the strongest compact
    return near the spot enlarged below.  Returns the passes with their measurements."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    found = fetch(near(e, n))
    shots = []
    for s in found:
        try:
            p = patch(read_jsf(path_of(s)), e, n, half)
        except Exception as err:                           # a damaged file
            print("  unreadable:", s["name"], repr(err)[:60])
            continue
        if p is not None and p["ground_range"] < 620:
            p["m"] = measure(p)
            shots.append((s, p))
    if not shots:
        print("no pass holds this spot")
        return []
    fig, axes = plt.subplots(2, len(shots), figsize=(5.6 * len(shots), 11), squeeze=False)
    for k, (s, p) in enumerate(shots):
        img, sp, step = p["img"], p["ping_spacing"], p["step"]
        x0 = p["g_first"] - p["ground_range"]
        ext = [x0, x0 + img.shape[1] * step, (img.shape[0] - p["row0"]) * sp, -p["row0"] * sp]
        ax = axes[0, k]
        ax.imshow(img, cmap="gray_r", vmin=0.3, vmax=3.0, aspect="auto", interpolation="nearest", extent=ext)
        ax.plot(0, 0, "c+", ms=10)
        ax.set_title("%s %s, dive %s, %s\n%s side at %.0f m range, %.0f m above the bottom" % (
            s["cruise"], s["name"], s["dive"], s["start"][:16], p["side"], p["ground_range"], p["alt"]), fontsize=8)
        ax.set_ylabel("m along the track")
        m = p["m"]
        ax2 = axes[1, k]
        if m:
            ax.plot(m["across"], m["along"], "o", mfc="none", mec="r", ms=14)
            ax2.imshow(img, cmap="gray_r", vmin=0.3, vmax=4.0, aspect="auto", interpolation="nearest", extent=ext)
            ax2.set_xlim(m["across"] - zoom, m["across"] + zoom)
            ax2.set_ylim(m["along"] + zoom, m["along"] - zoom)
            ax2.set_title("strongest return within 60 m: %.1f x the floor, %d pings, %.0f m long less the beam, %.1f m across,\nshadow %.0f m, height about %.1f m" % (
                m["peak"], m["pings"], m["length"], m["width"], m["shadow"], m["height"]), fontsize=8)
        ax2.set_xlabel("m across the track from the spot (range increases to the right)")
        ax2.set_ylabel("m along the track")
    fig.suptitle((title + "  " if title else "") + "raw side-scan around UTM 1N %.0f E %.0f N; dark is a strong return, white a shadow\n"
                 "Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US" % (e, n), fontsize=9)
    plt.tight_layout()
    plt.savefig(out, dpi=100)
    plt.close(fig)
    return shots


if __name__ == "__main__":
    e, n = float(sys.argv[2]), float(sys.argv[3])
    if sys.argv[1] == "near":
        for s in near(e, n):
            print("%7d %-16s %-7s %-9s %s  %4.0f m  %.1f MB" % (s["uid"], s["name"], s["cruise"], s["dive"], s["start"], s["dist"], s["bytes"] / 1e6))
    else:
        for s, p in view(e, n, sys.argv[4]):
            print(s["name"], s["dive"], p["side"], round(p["ground_range"]), "m", {k: round(v, 1) for k, v in (p["m"] or {}).items()})
