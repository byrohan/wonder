"""Where the 2009 team went back for a closer look.

The survey flew 60 m above the seabed with a 120 kHz sonar reaching 600 m a side.  Some raw files in the
public archive are several times the usual size, and the listing gives most of them no position.  Their own
headers show why: in them the vehicle has left its lane, dropped to 10 or 20 m above the bottom and switched
to its 410 kHz sonar at 50 to 100 m of range.  Those are the team's second looks at targets it had picked.
This script reads every such file, keeps where and how the vehicle flew, and groups the close passes into
sites.  It also keeps a small picture of each close pass.

    python3 waitt_relooks.py fetch [i/n]    # about 14 GB of raw files, a few at a time; each is deleted once read
    python3 waitt_relooks.py                # writes out/waitt_relooks.csv, .json and .png; for each site flown at
                                            # photo height it also fetches the ordinary survey passes (0.3 GB)
"""
import csv
import gzip
import json
import os
import struct
import sys
import warnings
import xml.etree.ElementTree as ET

import numpy as np

import waitt_raw as wr

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
C = os.path.join(wr.D, "relooks")
BIG = 60e6                # bytes; an ordinary ten-minute survey file is 20 to 28 MB (48 MB on vehicle A in March)
LOW = (3.0, 45.0)         # metres above the bottom that count as a close pass
SITE_GAP = 400.0          # metres between close passes of different sites


def listing():
    """Every raw file, with or without a position in the listing."""
    out = []
    for u in wr.SETS:
        wr.segments() if not os.path.exists(os.path.join(wr.D, "files_%d.xml" % u)) else None
        for f in ET.parse(os.path.join(wr.D, "files_%d.xml" % u)).getroot().iter("file"):
            ev = f.find("metadata/related_events/event")
            a = f.find("metadata/start")
            out.append(dict(uid=int(f.attrib["data_uid"]), cruise=f.attrib.get("entry_id", ""), name=f.find("file_info/file_name").text.strip(),
                            bytes=int(f.find("file_info").attrib["data_file_size"]), dive=ev.attrib.get("name", "") if ev is not None else "",
                            listed_position=a is not None and "lon" in a.attrib))
    return out


def candidates():
    """Files well over the usual size for their own dive (one vehicle recorded larger files all through March)."""
    ff = listing()
    med = {}
    for f in ff:
        med.setdefault(f["dive"], []).append(f["bytes"])
    med = {d: float(np.median(v)) for d, v in med.items()}
    return sorted([f for f in ff if f["bytes"] > BIG and f["bytes"] > 1.6 * med[f["dive"]]], key=lambda f: (f["cruise"], f["name"]))


def read(path):
    """Per ping of every side-scan subsystem and channel: time, position, depth, height, heading, settings, and
    the echo itself as a small picture (each ping cut to 400 range bins, log scale, one byte)."""
    b = gzip.open(path).read()
    rows, pics = {}, {}
    i = 0
    while i + 16 <= len(b):
        mark, _, _, mtype, _, sub, chan, _, _, n = struct.unpack_from("<HBBHBBBBHI", b, i)
        if mark != 0x1601:
            break
        if mtype == 80:
            h = i + 16
            t = struct.unpack_from("<i", b, h)[0]
            ms = struct.unpack_from("<i", b, h + 200)[0] if n >= 204 else 0
            fmt = struct.unpack_from("<h", b, h + 34)[0]
            x, y, units = struct.unpack_from("<iih", b, h + 80)
            ns, si = struct.unpack_from("<HI", b, h + 114)
            f0, f1 = struct.unpack_from("<HH", b, h + 126)
            depth, alt = struct.unpack_from("<i", b, h + 136)[0], struct.unpack_from("<i", b, h + 144)[0]
            wf = struct.unpack_from("<h", b, h + 168)[0]
            hdg = struct.unpack_from("<h", b, h + 172)[0]
            rows.setdefault((sub, chan), []).append((t, x / 600000.0 if units == 2 else np.nan, y / 600000.0 if units == 2 else np.nan,
                                                     depth / 1000.0, alt / 1000.0, hdg / 100.0, ns * si * 1e-9 * 750.0, (f0 + f1) / 200.0, si))
            if fmt in (0, 1) and 240 + 2 * ns * (fmt + 1) <= n and ns >= 400:
                a = np.frombuffer(b, "<i2" if fmt else "<u2", ns * (fmt + 1), h + 240).astype(np.float32)
                if fmt:
                    a = np.hypot(a[0::2], a[1::2])
                a = a[:ns - ns % 400].reshape(400, -1).mean(1) * 2.0 ** -wf
                pics.setdefault((sub, chan), []).append(a)
        i += 16 + n
    out = {}
    for k, r in rows.items():
        out["meta_%d_%d" % k] = np.array(r, np.float64)
        if k in pics and len(pics[k]) == len(r):
            p = np.log10(np.maximum(np.stack(pics[k]), 1e-6))
            lo, hi = np.percentile(p, 1), np.percentile(p, 99.9)
            out["pic_%d_%d" % k] = np.clip((p - lo) / max(hi - lo, 1e-6) * 255, 0, 255).astype(np.uint8)
    return out


def fetch():
    os.makedirs(C, exist_ok=True)
    part = sys.argv[2] if len(sys.argv) > 2 else "0/1"
    i, m = (int(v) for v in part.split("/"))
    wr.J = wr.J + "_relooks_%d" % i
    for k, f in enumerate(candidates()):
        out = os.path.join(C, "%s_%s_%s.npz" % (f["dive"], f["cruise"], f["name"][:-4]))
        if k % m != i or os.path.exists(out):
            continue
        try:
            if not wr.fetch([f]):
                print("not fetched", f["name"], flush=True)
                continue
            d = read(wr.path_of(f))
            np.savez_compressed(out + ".part.npz", **d)
            os.replace(out + ".part.npz", out)
            low = {k2[5:]: int(((v[:, 4] > LOW[0]) & (v[:, 4] < LOW[1])).sum()) for k2, v in d.items() if k2.startswith("meta")}
            print(f["dive"], f["cruise"], f["name"], "%.0f MB" % (f["bytes"] / 1e6), "pings within 45 m of the bottom:", low, flush=True)
        except Exception as err:
            print("unreadable", f["name"], repr(err)[:100], flush=True)
        if os.path.exists(wr.path_of(f)):
            os.remove(wr.path_of(f))


def passes():
    """Every stretch of pings flown 3 to 45 m above the bottom, from the files read."""
    import glob
    out = []
    for p in sorted(glob.glob(os.path.join(C, "*.npz"))):
        z = np.load(p)
        dive, cruise, name = os.path.basename(p)[:-4].split("_")
        for k in z.files:
            if not k.startswith("meta") or not k.endswith("_0"):          # one channel is enough for the track
                continue
            a = z[k]
            ok = (a[:, 4] > LOW[0]) & (a[:, 4] < LOW[1]) & np.isfinite(a[:, 1]) & (a[:, 3] > 1000)
            if ok.sum() < 50:
                continue
            a = a[ok]
            e, n = wr.TO_UTM.transform(a[:, 1], a[:, 2])
            out.append(dict(dive=dive, cruise=cruise, file=name, sub=int(k.split("_")[1]), t=a[:, 0], e=np.asarray(e), n=np.asarray(n), lon=a[:, 1], lat=a[:, 2],
                            alt=a[:, 4], hdg=a[:, 5], range_m=float(np.median(a[:, 6])), khz=float(np.median(a[:, 7])), depth=a[:, 3]))
    return out


def sites(pp):
    """Close passes grouped by place: pings of one dive within SITE_GAP of each other."""
    groups = []
    for p in sorted(pp, key=lambda p: p["t"][0]):
        ce, cn = np.median(p["e"]), np.median(p["n"])
        for g in groups:
            if g["dive"] == p["dive"] and np.hypot(g["e"] - ce, g["n"] - cn) < SITE_GAP:
                g["parts"].append(p)
                allE = np.concatenate([q["e"] for q in g["parts"]])
                allN = np.concatenate([q["n"] for q in g["parts"]])
                g["e"], g["n"] = float(np.median(allE)), float(np.median(allN))
                break
        else:
            groups.append(dict(dive=p["dive"], e=float(ce), n=float(cn), parts=[p]))
    return groups


def main():
    import datetime
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pp = passes()
    gg = sites(pp)
    cand = list(csv.DictReader(open(os.path.join(O, "waitt_candidates_all.csv"))))
    ce, cn = np.array([float(c["utm_e"]) for c in cand]), np.array([float(c["utm_n"]) for c in cand])
    con = [r for r in csv.DictReader(open(os.path.join(O, "waitt_contacts.csv"))) if r["verdict"] == "real"] if os.path.exists(os.path.join(O, "waitt_contacts.csv")) else []
    hide = np.load(os.path.join(O, "waitt_hide.npz")) if os.path.exists(os.path.join(O, "waitt_hide.npz")) else None
    rows = []
    gg = [g for g in gg if np.median(np.concatenate([q["lat"] for q in g["parts"]])) > -5]      # the trials off Samoa are not the search
    for k, g in enumerate(gg):
        t = np.concatenate([q["t"] for q in g["parts"]])
        e, n = np.concatenate([q["e"] for q in g["parts"]]), np.concatenate([q["n"] for q in g["parts"]])
        alt, hdg = np.concatenate([q["alt"] for q in g["parts"]]), np.concatenate([q["hdg"] for q in g["parts"]]) % 360
        lon, lat = wr.TO_UTM.transform(g["e"], g["n"], direction="INVERSE")
        turns = int((np.abs((np.diff(hdg[::50]) + 180) % 360 - 180) > 120).sum())
        d = np.hypot(ce - g["e"], cn - g["n"])
        dc = min([np.hypot(float(r["utm_e"]) - g["e"], float(r["utm_n"]) - g["n"]) for r in con] or [np.nan])
        rough = ""
        if hide is not None:
            j = np.argmin(np.hypot(hide["east_m"] - g["e"], hide["north_m"] - g["n"]))
            rough = round(float(hide["roughness"][j]), 1) if np.hypot(hide["east_m"][j] - g["e"], hide["north_m"][j] - g["n"]) < 400 else ""
        rows.append(dict(site=k + 1, dive=g["dive"], lat=round(float(lat), 5), lon=round(float(lon), 5), utm_e=round(g["e"], 1), utm_n=round(g["n"], 1),
                         start=datetime.datetime.fromtimestamp(float(t.min()), datetime.timezone.utc).strftime("%Y-%m-%d %H:%M"),
                         minutes=round(float(len(t) * np.median(np.diff(t[:2000])) / 60.0) if len(t) > 2 and np.median(np.diff(t[:2000])) > 0 else (t.max() - t.min()) / 60.0, 1),
                         span_minutes=round(float(t.max() - t.min()) / 60.0, 1),
                         height_m=round(float(np.median(alt)), 1), lowest_m=round(float(alt.min()), 1), khz=round(float(np.median([q["khz"] for q in g["parts"]]))),
                         range_m=round(float(np.median([q["range_m"] for q in g["parts"]]))), extent_m=round(float(max(np.ptp(e), np.ptp(n)))), reversals=turns,
                         kind="photo height" if np.median(alt) < 15 else "close sonar pass",
                         files=" ".join(sorted({q["file"] for q in g["parts"]})), roughness=rough,
                         nearest_scan_candidate_m=round(float(d.min())), nearest_confirmed_contact_m=round(float(dc)) if np.isfinite(dc) else ""))
    # how each target looked in the ordinary survey passes, before the team went back to it
    import waitt_contacts as wc
    segs = wr.segments()
    os.makedirs(os.path.join(wr.D, "relook_targets"), exist_ok=True)
    for r in rows:
        r.update(survey_passes="", survey_peak_x_floor="", survey_days_before="")
        if r["kind"] != "photo height" or r["span_minutes"] < 15:
            continue
        cache = os.path.join(wr.D, "relook_targets", "%d_%d.npz" % (r["utm_e"], r["utm_n"]))
        if os.path.exists(cache):
            ps = list(np.load(cache, allow_pickle=True)["passes"])
        else:
            ps = wc.check(dict(utm_e=r["utm_e"], utm_n=r["utm_n"]), segs)
            np.savez_compressed(cache, passes=np.array(ps, dtype=object))
        ps = [p for p in ps if p["good"] and p["when"] < r["start"].replace(" ", "T")]
        if ps:
            best = max(ps, key=lambda p: p["peak"])
            r["survey_passes"] = " | ".join("%s %s %dm %.1fx %.0fm long %.1fm high" % (p["dive"], p["when"][5:10], p["range_m"], p["peak"], p["length"], p["height"]) for p in ps)
            r["survey_peak_x_floor"] = round(best["peak"], 1)
            t0 = datetime.datetime.strptime(best["when"], "%Y-%m-%dT%H:%M")
            r["survey_days_before"] = round((datetime.datetime.strptime(r["start"], "%Y-%m-%d %H:%M") - t0).total_seconds() / 86400.0, 1)
    with open(os.path.join(O, "waitt_relooks.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    photo = [r for r in rows if r["kind"] == "photo height" and r["span_minutes"] >= 15]
    res = dict(oversized_files=len(candidates()), files_with_close_passes=len({(p["dive"], p["file"]) for p in pp}), sites=len(rows), dives=sorted({r["dive"] for r in rows}),
               photo_height_sites=len(photo), photo_height_minutes=round(sum(r["span_minutes"] for r in photo)),
               weakest_target_chased_x_floor=min([r["survey_peak_x_floor"] for r in photo if r["survey_peak_x_floor"] != ""] or [None]),
               photo_height_sites_on_rough_ground=sum(r["roughness"] != "" and r["roughness"] > 16 for r in photo),
               within_150m_of_a_scan_candidate=sum(r["nearest_scan_candidate_m"] <= 150 for r in rows),
               within_150m_of_a_confirmed_contact=sum(r["nearest_confirmed_contact_m"] != "" and r["nearest_confirmed_contact_m"] <= 150 for r in rows))
    # how much of the survey had been flown by the first second look, and by the second
    L = np.array([np.hypot(q["x1"] - q["x0"], q["y1"] - q["y0"]) for q in segs])
    ok = (L > 50) & (L < 2500) & (np.array([q["y0"] for q in segs]) > 0)
    day = np.array([q["start"][:10] for q in segs])
    firsts = sorted(r["start"][:10] for r in photo)
    res["share_of_track_flown_before_the_first_second_look"] = round(float(L[ok & (day < firsts[0])].sum() / L[ok].sum()), 3) if firsts else None
    res["share_of_track_flown_before_the_second"] = round(float(L[ok & (day < firsts[1])].sum() / L[ok].sum()), 3) if len(firsts) > 1 else None
    json.dump(res, open(os.path.join(O, "waitt_relooks.json"), "w"), indent=1)
    for r in rows:
        print("%2d %-9s %8.5fN %10.5fW  %s  %5.1f min  %4.1f m up  %3d kHz %3d m  extent %4d m  turns %2d  rough %-5s  scan %5d m  confirmed %s  %s" % (
            r["site"], r["dive"], r["lat"], -r["lon"], r["start"][5:], r["span_minutes"], r["height_m"], r["khz"], r["range_m"], r["extent_m"], r["reversals"], r["roughness"],
            r["nearest_scan_candidate_m"], r["nearest_confirmed_contact_m"], r["survey_passes"]))
    print(json.dumps(res))
    fig, ax = plt.subplots(figsize=(9, 10))
    fp = os.path.join(O, "waitt_cover.npz")
    ax.scatter([float(c["lon"]) for c in cand], [float(c["lat"]) for c in cand], s=3, color="0.75", label="scan candidates (section 61)")
    ax.scatter([float(r["lon"]) for r in con], [float(r["lat"]) for r in con], s=30, facecolors="none", edgecolors="tab:blue", label="confirmed on two passes (section 64)")
    ax.scatter([r["lon"] for r in rows if r not in photo], [r["lat"] for r in rows if r not in photo], s=25, marker="+", color="tab:orange", label="close sonar pass, 20 to 30 m up")
    ax.scatter([r["lon"] for r in photo], [r["lat"] for r in photo], s=70, marker="x", color="tab:red", label="the 2009 team's second looks at photo height")
    for r in photo:
        ax.annotate(str(r["site"]), (r["lon"], r["lat"]), textcoords="offset points", xytext=(4, 4), fontsize=7, color="tab:red")
    ax.plot([-176.6167], [0.8067], "k^")
    ax.annotate("Howland", (-176.6167, 0.8067), textcoords="offset points", xytext=(5, 0), fontsize=8)
    ax.plot([-176.479], [0.195], "k^")
    ax.annotate("Baker", (-176.479, 0.195), textcoords="offset points", xytext=(5, 0), fontsize=8)
    ax.set_xlabel("longitude")
    ax.set_ylabel("latitude")
    ax.set_aspect("equal")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title("Where the 2009 team flew low for a second look, from the raw files' own headers\nData: Waitt, Rissolo and Dessner, MGDS, CC BY-NC-SA 3.0 US", fontsize=9)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "waitt_relooks.png"), dpi=110)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "fetch":
        fetch()
    else:
        main()
