#!/usr/bin/env python3
"""The 1937 direction finders tested on a transmitter whose position is known: the cutter Itasca.

The case that the radio bearings of 4-5 July 1937 point at Gardner rests on readings such as "213 degrees
from Mokapu" (Gardner bears 213 from Mokapu). The same instruments also took bearings on the Itasca, which
was sending on 3105 kHz and whose hourly positions survive. That is a calibration nobody had put beside the
"Gardner" readings on this challenge.

Sources, all in Randall Jacobson's database on tighar.org (fetched into data/jacobson/, not in git):
  NAVIG/ITASCA.PDF     the ship's track from her deck log, every half hour or hour, GMT
  RADIOLOG/RADREST.PDF radio logs and the Pan American memoranda, by record number
  RADIOMES/MSG9.PDF    Navy and Coast Guard messages, by record number
What the records say (paraphrased; record numbers are Jacobson's):
  RADREST 1757  Pan American's report from Mokapu: shortly before the dashes of 0630 GMT 5 July they "had
                taken bearings on the Itasca on this frequency", about 210 degrees; on the dashes, about 213.
  RADREST 1703  the Honolulu memo gives the evening's average on the weak carrier as about 215, "very doubtful".
  RADREST 1700, 1756, 1718  the bearing of 1523-1530 GMT 4 July: 213 (Honolulu), 210 (the Mokapu report, whose
                writer believed the signal was the Itasca's), 213.5 (as Wake logged it).
  RADREST 1740  1512 GMT 4 July: Midway could take no bearing; Honolulu "reported taking a QTE on it which
                might be 175 approximately". This is Mokapu's reading, not Midway's.
  RADREST 1750  0638 GMT 5 July: Midway, a quick shot of about 201 on a short faint voice signal.
  RADREST 1753  1103 GMT 5 July: Midway, 175 on a strong steady unmodulated carrier that lasted over two hours;
                the operator put it down to a foreign station and discarded it.
  RADREST 1499  1105 GMT 5 July: Howland, weak carrier, SSE or NNW by pocket compass.
  RADREST 1728, 1758, 1271  1223-1236 GMT 5 July: Wake, 144 (140 in the Mokapu report); the Itasca's own log
                has her sending on 3105 at 1223 (shown by Vermilion, R2).
  MSG9 453/808  0815 GMT 6 July, Itasca to Honolulu: "for purpose determining corrective factor on Earhart
                bearing" take a bearing on the Itasca on 3105 at 2215 and 2315 Honolulu time.
  MSG9 465      the answer: Mokapu 196.5 (printed "196R5") at 2317 Honolulu time, "believed to be on Itasca
                phone transmitter". 2317 Honolulu time is 0947 GMT 6 July; the Itasca's log has her sending on
                3105 at 0945 (RADREST 1378).
  RADREST 1540, 1367, 1377  the Howland compass bearings on the Itasca of 6 July (worked by Vermilion, R5).
The Itasca's log shows her sending on 3105 kHz at 0030, 0100, 0300, 0306 and 0330 GMT on 5 July and not again
until 0730, so the Mokapu bearing "on the Itasca" is placed at each of those times and the spread is reported.
True bearings are geodesics on WGS84. Station coordinates are approximate (0.05 degree, under 0.1 degree of
bearing at these ranges). Magnetic variation at Howland 9.5 E. Writes out/bearings_itasca.json, .png and
out/itasca_track.csv"""
import os, re, json
import numpy as np, pandas as pd
import requests
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data", "jacobson"); O = os.path.join(H, "out"); G = Geod(ellps="WGS84")
URL = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/ITASCA.PDF"
DF = {"Mokapu": (21.45, -157.77), "Midway": (28.21, -177.37), "Wake": (19.28, 166.65), "Howland": (0.807, -176.617)}
GARDNER = (-4.675, -174.518); VAR_HOWLAND = 9.5
SENT_5_JULY = ["1937-07-05 00:30", "1937-07-05 01:00", "1937-07-05 03:00", "1937-07-05 03:06", "1937-07-05 03:30"]   # Itasca on 3105 before the 0630 dashes (RADREST 1209, 1215, 1221, 1222, 1226)
# bearings taken on the Itasca: (station, reading, time GMT, note)
KNOWN = [("Mokapu", 210.0, "1937-07-05 03:30", "shortly before the 0630 dashes (RADREST 1757); time taken as her last 3105 call before them"),
         ("Mokapu", 196.5, "1937-07-06 09:47", "the test the Itasca asked for (MSG9 453, 465)")]
# bearings on signals of unknown origin: (station, reading or readings, time GMT, what the record says of the signal)
UNKNOWN = [("Mokapu", (175.0,), "1937-07-04 15:12", "faint voice; 'might be 175'; relayed by Midway"),
           ("Mokapu", (213.0, 210.0, 213.5), "1937-07-04 15:26", "weak, swinging carrier; 213, 210 or 213.5 by three reports"),
           ("Mokapu", (213.0, 215.0), "1937-07-05 06:30", "dashes after the KGMB broadcast; 213, or 215 'very doubtful'"),
           ("Midway", (201.0,), "1937-07-05 06:38", "faint, short voice signal; 'quick shot'"),
           ("Midway", (175.0,), "1937-07-05 11:03", "strong steady carrier for over two hours; discarded by the operator"),
           ("Howland", (167.0,), "1937-07-05 11:05", "weak carrier; SSE or NNW by pocket compass"),
           ("Wake", (144.0, 140.0), "1937-07-05 12:23", "unsteady voice carrier, 13 minutes; 144, or 140 in the Mokapu report")]

def off(a, b): return (a - b + 180) % 360 - 180

def track():
    """The Itasca's positions from the PDF, as a frame indexed by GMT."""
    p = os.path.join(D, "ITASCA.PDF")
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True); open(p, "wb").write(requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=120).content)
    import fitz
    rows = []
    for page in fitz.open(p):
        for ln in page.get_text().splitlines():
            m = re.match(r"\s*(\d\d) (\d\d) (\d{4})\s+\*?(\d{4})\s+(-?)\s*(\d+)\s+([\d.]+)\s*(-?)\s*(\d+)\s+([\d.]+)\s", ln)
            if not m: continue
            d, mo, y, t, s1, a, b, s2, c, e = m.groups()
            if int(t[:2]) > 23 or int(t[2:]) > 59: continue
            rows.append((pd.Timestamp(int(y), int(mo), int(d), int(t[:2]), int(t[2:])), (-1 if s1 else 1) * (int(a) + float(b) / 60), (-1 if s2 else 1) * (int(c) + float(e) / 60)))
    f = pd.DataFrame(rows, columns=["gmt", "lat", "lon"]).drop_duplicates("gmt").set_index("gmt").sort_index()
    return f

def at(f, when):
    """Position at a time, linear between rows (longitude unwrapped across the date line)."""
    t = pd.Timestamp(when); x = f.index.values.astype("datetime64[s]").astype("int64"); tv = int(t.timestamp()); lon = np.degrees(np.unwrap(np.radians(f.lon.values)))
    la = float(np.interp(tv, x, f.lat.values)); lo = float(np.interp(tv, x, lon))
    return la, (lo + 180) % 360 - 180

def brg(site, la, lo):
    az, _, dist = G.inv(DF[site][1], DF[site][0], lo, la); return az % 360, dist / 1852

def main():
    f = track(); f.round(4).to_csv(os.path.join(O, "itasca_track.csv"))
    out = dict(track_rows=int(len(f)), track_from=str(f.index[0]), track_to=str(f.index[-1]))
    # 1. the instrument on a known transmitter
    cal = []
    for site, read, when, note in KNOWN:
        la, lo = at(f, when); tb, nm = brg(site, la, lo)
        cal.append(dict(station=site, reading=read, gmt=when, itasca_lat=round(la, 3), itasca_lon=round(lo, 3), itasca_true_bearing=round(tb, 1), range_nm=round(nm), reading_minus_true=round(off(read, tb), 1), cross_track_error_nm=round(float(nm * np.sin(np.radians(abs(off(read, tb)))))), note=note))
    alt = [round(brg("Mokapu", *at(f, w))[0], 1) for w in SENT_5_JULY] + [round(brg("Mokapu", *at(f, w))[0], 1) for w in ("1937-07-05 06:30", "1937-07-05 07:30", "1937-07-05 08:15")]
    cal[0]["itasca_true_bearing_at_each_3105_call_0030_to_0815"] = alt; cal[0]["reading_minus_true_range"] = [round(off(210, max(alt)), 1), round(off(210, min(alt)), 1)]
    gb_mok, g_nm = brg("Mokapu", *GARDNER)
    out["on_the_itasca"] = cal
    out["gardner_from_mokapu"] = dict(true_bearing=round(gb_mok, 1), range_nm=round(g_nm), cross_track_nm_per_degree=round(float(g_nm * np.sin(np.radians(1))), 1))
    print("Bearings taken on the Itasca (a transmitter whose position is known):")
    for c in cal: print(f"  {c['station']} read {c['reading']:.1f} at {c['gmt']} GMT; she was at {c['itasca_lat']:.2f} N {c['itasca_lon']:.2f}, true bearing {c['itasca_true_bearing']:.1f}, {c['range_nm']} nm off: reading minus true {c['reading_minus_true']:+.1f} deg ({c['cross_track_error_nm']} nm across the line of sight)")
    print(f"  the first, placed at each of her 3105 calls from 0030 to 0815 GMT 5 July: true bearing {min(alt):.1f}-{max(alt):.1f}, so the error is {cal[0]['reading_minus_true_range'][0]:+.1f} to {cal[0]['reading_minus_true_range'][1]:+.1f}")
    print(f"  Gardner from Mokapu: true bearing {gb_mok:.1f}, {g_nm:.0f} nm; one degree there is {g_nm * np.sin(np.radians(1)):.0f} nm across")
    # 2. the unknown signals: how far is each reading from Gardner and from the Itasca at that minute
    rows = []
    print("\nBearings on signals of unknown origin. Degrees from the reading to Gardner and to the Itasca at that minute:")
    for site, reads, when, note in UNKNOWN:
        la, lo = at(f, when); ib, inm = brg(site, la, lo); gb, gnm = brg(site, *GARDNER)
        if site == "Howland":                                                       # SSE or NNW magnetic, a 16-point sector either way
            t = (reads[0]) % 360; dg = min(abs(off(gb, t)), abs(off(gb, t + 180))); di = min(abs(off(ib, t)), abs(off(ib, t + 180)))
            r = dict(station=site, gmt=when, readings=["SSE or NNW magnetic (167 or 347 true)"], gardner_true=round(gb, 1), itasca_true=round(ib, 1), off_gardner=[round(dg, 1)], off_itasca=[round(di, 1)], signal=note)
        else:
            r = dict(station=site, gmt=when, readings=list(reads), gardner_true=round(gb, 1), itasca_true=round(ib, 1), off_gardner=[round(off(x, gb), 1) for x in reads], off_itasca=[round(off(x, ib), 1) for x in reads], signal=note)
        r["itasca_lat"] = round(la, 3); r["itasca_lon"] = round(lo, 3); r["gardner_and_itasca_apart_deg"] = round(abs(off(gb, ib)), 1); rows.append(r)
        print(f"  {site:7s} {when[5:]}  read {'/'.join(str(x) for x in r['readings']):38s} Gardner {gb:5.1f} ({'/'.join(f'{x:+.1f}' for x in r['off_gardner'])})  Itasca {ib:5.1f} ({'/'.join(f'{x:+.1f}' for x in r['off_itasca'])})  | {note}")
    out["unknown_signals"] = rows
    # 3. Mokapu's readings side by side
    known = [c["reading"] for c in cal if c["station"] == "Mokapu"]; errs = [c["reading_minus_true"] for c in cal if c["station"] == "Mokapu"]
    mok = [r for r in rows if r["station"] == "Mokapu" and r["readings"][0] != 175.0]
    side = dict(read_on_the_itasca=known, error_on_the_itasca=errs, read_on_the_unknown_signals=[r["readings"] for r in mok],
                unknown_minus_reading_on_itasca_5_july=[[round(x - 210.0, 1) for x in r["readings"]] for r in mok],
                error_if_the_source_was_gardner=[r["off_gardner"] for r in mok], error_if_the_source_was_where_the_itasca_was=[r["off_itasca"] for r in mok],
                true_bearing_if_the_error_was_as_on_the_itasca=[[round(x - e, 1) for e in errs] for x in (213.0, 215.0)],
                mokapu_two_readings_11_to_18_minutes_apart_4_july=dict(readings=[175.0, 213.0], apart_deg=38.0))
    out["mokapu_side_by_side"] = side
    print(f"\nMokapu read {known[0]:.0f} on the Itasca and 213-215 on the signals said to come from Gardner: {213 - known[0]:.0f} to {215 - known[0]:.0f} deg apart, though the Itasca and Gardner were {mok[1]['gardner_and_itasca_apart_deg']:.1f} deg apart as seen from Mokapu.")
    print(f"If the instrument was as wrong on those signals as on the Itasca ({errs[0]:+.1f}, {errs[1]:+.1f}), a reading of 213 means a true bearing of {213 - errs[0]:.0f} or {213 - errs[1]:.0f}; the Itasca bore {mok[1]['itasca_true']:.1f}, Howland {brg('Mokapu', *DF['Howland'])[0]:.1f}, Gardner {gb_mok:.1f}.")
    # 4. Howland's compass on the Itasca, 6 July (Vermilion's R5 worked this; repeated here from the same track for the table)
    hw = []
    for when, label, centre in (("1937-07-06 08:00", "NNW or SSE", 337.5), ("1937-07-06 09:30", "NW (time of the reading uncertain)", 315.0)):
        la, lo = at(f, when); tb, nm = brg("Howland", la, lo); mag = (tb - VAR_HOWLAND) % 360
        hw.append(dict(gmt=when, reading=label, reading_centre_magnetic=centre, itasca_magnetic_bearing=round(mag, 1), reading_minus_actual=round(off(centre, mag), 1), range_nm=round(nm)))
        print(f"Howland on the Itasca {when[5:]}: read {label} ({centre}), she bore {mag:.1f} magnetic at {nm:.0f} nm: {off(centre, mag):+.1f}")
    out["howland_on_the_itasca_6_july"] = hw
    out["summary"] = dict(known_transmitter_errors_deg=[c["reading_minus_true"] for c in cal] + [h["reading_minus_actual"] for h in hw],
                          note="Three of four bearings on a known transmitter were 19 to 36 degrees wrong. The Itasca's log has her listening, not sending, at 1523-1530 GMT 4 July and 0630 GMT 5 July, so this does not say those signals were hers; it says the instrument that read 213 could not tell her direction from Gardner's.")
    json.dump(out, open(os.path.join(O, "bearings_itasca.json"), "w"), indent=1)
    figure(f, cal, rows)

def figure(f, cal, rows):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8.6, 6.2)); mla, mlo = DF["Mokapu"]
    X = lambda lo: (lo + 360) % 360
    def ray(b, n=2300, **k):
        lo2, la2, _ = G.fwd(mlo, mla, b, n * 1852); pts = G.npts(mlo, mla, lo2, la2, 60); ax.plot([X(mlo)] + [X(p[0]) for p in pts], [mla] + [p[1] for p in pts], **k)
    ray(210, color="#c0392b", lw=2, label="read 210 on the Itasca, 5 July"); ray(196.5, color="#c0392b", lw=2, ls="--", label="read 196.5 on the Itasca, 6 July")
    ray(213, color="#2c3e50", lw=1.4, label="read 213 on the unknown signals"); ray(215, color="#2c3e50", lw=1.4, ls=":", label="read 215 (5 July, 'very doubtful')")
    for c, mk in zip(cal, ("o", "s")):
        ax.plot(X(c["itasca_lon"]), c["itasca_lat"], mk, color="#c0392b", ms=9, zorder=5); ax.plot([X(mlo), X(c["itasca_lon"])], [mla, c["itasca_lat"]], color="#c0392b", lw=0.8, alpha=0.5, label="where she really was (line of sight)" if mk == "o" else None); ax.annotate(f"Itasca, {c['gmt'][8:10]} July\ntrue {c['itasca_true_bearing']:.0f}", (X(c["itasca_lon"]), c["itasca_lat"]), xytext=(-78, 6), textcoords="offset points", fontsize=9, color="#c0392b")
    tr = f[(f.index >= "1937-07-04") & (f.index <= "1937-07-06 12:00")]; ax.plot(X(tr.lon.values), tr.lat.values, color="#c0392b", lw=0.7, alpha=0.6)
    for name, (la, lo), dx in (("Mokapu", DF["Mokapu"], (6, 4)), ("Gardner", GARDNER, (8, -4)), ("Howland", DF["Howland"], (8, -3))):
        ax.plot(X(lo), la, "k^" if name in DF and name != "Howland" else "ko", ms=6); ax.annotate(name, (X(lo), la), xytext=dx, textcoords="offset points", fontsize=10)
    ax.set_xlim(176, 204); ax.set_ylim(-8, 30); ax.set_xticks(range(176, 205, 4)); ax.set_xticklabels([f"{x}E" if x < 180 else ("180" if x == 180 else f"{360 - x}W") for x in range(176, 205, 4)])
    ax.set_ylabel("latitude"); ax.grid(alpha=0.25); ax.legend(loc="upper left", fontsize=9, frameon=False); ax.text(176.4, -7.2, "Mokapu to Gardner: 214 true. Mokapu to the Itasca: 229 and 232 true.", fontsize=9)
    ax.set_title("The Mokapu direction finder read the Itasca where it read 'Gardner'", fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(O, "bearings_itasca.png"), dpi=130); plt.close(fig)

if __name__ == "__main__":
    main()
