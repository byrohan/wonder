"""A public back door to the Cape Leeuwin hydrophone: IDC picks in the ISC Bulletin.

The HA01 waveforms are not public, but the IDC's Reviewed Event Bulletin, which the
ISC republishes, lists the T-phase arrivals it associated with catalogued events at
H01W1-3: arrival time, measured back-azimuth and slowness.

1. The Mw 5.1 Carlsberg Ridge earthquake of 2014-03-07 07:40:39: when and from what
   bearing did HA01 actually receive its T phase?
2. The 40 M >= 4.5 Carlsberg Ridge earthquakes nearest in time (2013-03 to 2015-02,
   geometric bearing from HA01 294-308 deg, beyond 5,000 km): where the IDC picked a
   T phase at HA01, measured minus geometric bearing, and apparent speed. This calibrates the
   published 301.6 deg of the 01:34:50 signal against the direction of known sources.

    python bulletin.py      # ~20 requests to www.isc.ac.uk with pauses; writes results/bulletin.json
    python bulletin.py floor   # two catalogue queries; writes results/catalogue_floor.json
"""
import csv
import datetime as dt
import http.client
import io
import json
import re
import ssl
import time
import urllib.parse
import urllib.request

import numpy as np

import kaam
import scan
import seis

ISC = "https://www.isc.ac.uk/cgi-bin/web-db-run"
CACHE = seis.DATA / "isc"
G = kaam.G
SECTOR = (294.0, 308.0)      # geometric bearing from HA01: the Carlsberg Ridge either side of 301.6 deg
MAX_EVENTS = 40              # be gentle with the server
FIX = (2.11, 69.31)          # official least-squares fix of the 01:34:50 signal
INCOMPLETE = []              # server replies that came back cut short in this run


def get(name, params):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / name
    if f.exists() and f.stat().st_size > 300:
        return f.read_text()
    try:
        import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        ctx = ssl.create_default_context()
    req = urllib.request.Request(ISC + "?" + urllib.parse.urlencode(params), headers={"User-Agent": "wonder-mh370-seismic/1.0"})
    txt = ""
    for attempt in range(6):           # the server sometimes cuts a chunked reply short
        time.sleep(3 + 5 * attempt)
        try:
            txt = urllib.request.urlopen(req, timeout=400, context=ctx).read().decode("utf-8", "replace")
            break
        except http.client.IncompleteRead as e:
            txt = e.partial.decode("utf-8", "replace")
        except Exception:
            pass
    if "STOP" in txt or "Agencies whose data" in txt or "No events" in txt or "No arrivals" in txt:
        f.write_text(txt)              # cache complete replies only
    else:
        INCOMPLETE.append(name)        # reported in the results, so a short reply cannot pass unnoticed
        print("WARNING: incomplete reply from the ISC for", name, "- run again to fill it in")
    return txt


def ridge_events(d0, d1, min_mag=4.3):
    """Catalogued earthquakes on the Carlsberg and Central Indian ridges (event search is fast)."""
    p = dict(request="COMPREHENSIVE", out_format="CATCSV", searchshape="RECT", bot_lat=-15, top_lat=12, left_lon=55, right_lon=72,
             start_year=d0.year, start_month=d0.month, start_day=d0.day, start_time="00:00:00",
             end_year=d1.year, end_month=d1.month, end_day=d1.day, end_time="00:00:00", min_mag=min_mag, req_mag_type="Any")
    txt = get(f"cat_{d0:%Y%m%d}_{d1:%Y%m%d}_{min_mag}.txt", p)
    rows = []
    for line in txt.splitlines():
        c = [x.strip() for x in line.split(",")]
        if len(c) > 11 and c[0].isdigit():
            rows.append(dict(event=c[0], origin=dt.datetime.fromisoformat(f"{c[3]}T{c[4]}"), lat=float(c[5]), lon=float(c[6]),
                             magtype=c[10], mag=c[11]))
    return rows


def event_picks(r):
    """Measured azimuth/slowness at H01W1-3 from the ISF bulletin of one event."""
    o = r["origin"]
    a, b = o - dt.timedelta(minutes=2), o + dt.timedelta(minutes=2)
    p = dict(request="COMPREHENSIVE", out_format="ISF", searchshape="CIRC", ctr_lat=r["lat"], ctr_lon=r["lon"],
             radius=80, max_dist_units="km", start_year=a.year, start_month=a.month, start_day=a.day,
             start_time=a.strftime("%H:%M:%S"), end_year=b.year, end_month=b.month, end_day=b.day,
             end_time=b.strftime("%H:%M:%S"), include_phases="on")
    txt = get(f"isf_{r['event']}.txt", p)
    out = []
    for line in txt.splitlines():
        m = re.match(r"^(H01W\d)\s+([\d.]+)\s+([\d.]+)\s+T\s+(\d\d:\d\d:[\d.]+)\s+([\d.]+)(?:\s+([\d.]+))?", line)
        if m:
            out.append(dict(sta=m.group(1), time=m.group(4), azimuth=float(m.group(5)),
                            slowness_s_deg=float(m.group(6)) if m.group(6) else None))
    return out


def main():
    evs = ridge_events(dt.date(2013, 3, 1), dt.date(2015, 3, 1))
    out = {"ridge_events_M4.3+_2013-03_to_2015-02": len(evs)}
    cal = []
    n_asked = 0
    evs.sort(key=lambda r: abs((r["origin"] - dt.datetime(2014, 3, 8)).total_seconds()))   # nearest in time first
    for r in evs:
        g = G.Inverse(kaam.HA01[0], kaam.HA01[1], r["lat"], r["lon"])
        brg, dist = g["azi1"] % 360, g["s12"] / 1000
        if not (SECTOR[0] <= brg <= SECTOR[1]) or dist < 5000 or float(r["mag"] or 0) < 4.5:
            continue
        # the 40 nearest in time, plus every event within 700 km of the official fix of the 01:34:50 signal
        # (repeat.py table needs those). The choice must not depend on what happens to be cached.
        near_fix = seis.dist_km(r["lat"], r["lon"], *FIX) <= 700
        if n_asked >= MAX_EVENTS and not near_fix:
            continue
        n_asked += 1
        pk = event_picks(r)
        if not pk:
            continue
        az = float(np.mean([p["azimuth"] for p in pk]))
        h, m, sec_ = pk[0]["time"].split(":")
        arr = r["origin"].replace(hour=int(h), minute=int(m), second=0, microsecond=0) + dt.timedelta(seconds=float(sec_))
        if arr < r["origin"]:
            arr += dt.timedelta(days=1)
        tt = (arr - r["origin"]).total_seconds()
        cal.append(dict(origin_utc=r["origin"].isoformat(), lat=r["lat"], lon=r["lon"], mag=f"{r['magtype']} {r['mag']}",
                        dist_km=round(dist), geometric_bearing=round(brg, 2), measured_azimuth=round(az, 2),
                        measured_minus_geometric=round(az - brg, 2), t_arrival_utc=arr.isoformat(), travel_time_s=round(tt, 1),
                        apparent_speed_km_s=round(dist / tt, 4), slowness_s_deg=pk[0]["slowness_s_deg"], n_hydrophones=len(pk)))
    out["events_asked"] = n_asked
    out["incomplete_replies_this_run"] = list(INCOMPLETE)      # must be empty for the numbers below to be final
    out["events_with_ha01_T_picks"] = cal
    d = np.array([c["measured_minus_geometric"] for c in cal])
    v = np.array([c["apparent_speed_km_s"] for c in cal])
    out["azimuth_bias"] = dict(n=int(len(d)), mean=round(float(d.mean()), 2), median=round(float(np.median(d)), 2),
                               sd=round(float(d.std(ddof=1)), 2) if len(d) > 1 else None,
                               min=round(float(d.min()), 2), max=round(float(d.max()), 2))
    # one bad IDC azimuth (-5.1 deg, 2014-11-22) moves the mean; the median and the trimmed mean do not care
    w = np.sort(d)[1:-1]
    out["azimuth_bias"].update(trimmed_mean_without_extremes=round(float(w.mean()), 2), trimmed_sd=round(float(w.std(ddof=1)), 2),
                               robust_sd_from_mad=round(float(1.4826 * np.median(np.abs(d - np.median(d)))), 2))
    out["apparent_speed"] = dict(mean=round(float(v.mean()), 4), sd=round(float(v.std(ddof=1)), 4) if len(v) > 1 else None)
    m = next(c for c in cal if c["origin_utc"].startswith("2014-03-07T07:40:39"))
    t_ha = seis.EPOCH + dt.timedelta(seconds=kaam.T_HA01)
    arr = dt.datetime.fromisoformat(m["t_arrival_utc"])
    out["mainshock_at_ha01"] = dict(
        **m, origin_needed_for_0134_50_if_same_source_utc=(t_ha - dt.timedelta(seconds=m["travel_time_s"])).isoformat(),
        curtin_bearing_minus_mainshock_measured=round(301.6 - m["measured_azimuth"], 2),
        curtin_bearing_minus_mainshock_geometric=round(301.6 - m["geometric_bearing"], 2),
        cross_track_km_at_mainshock_range=round(float(np.radians(301.6 - m["measured_azimuth"]) * m["dist_km"])),
        kaam_T_peak_expected_if_same_source_utc=(t_ha - (arr - dt.datetime(2014, 3, 7, 7, 48, 58))).isoformat(),
        kaam_T_onset_expected_if_same_source_utc=(t_ha - (arr - dt.datetime(2014, 3, 7, 7, 48, 20))).isoformat(),
        kaam_burst_observed_utc="2014-03-08T00:29:58 onset, 00:30:07 peak")
    b = out["azimuth_bias"]
    out["curtin_signal_after_bias_correction"] = dict(
        published_bearing=301.6, published_sd=0.75, bias_median=b["median"], bias_trimmed_sd=b["trimmed_sd"],
        corrected_bearing=round(301.6 - b["median"], 2),
        mainshock_geometric_bearing=m["geometric_bearing"],
        difference_deg=round(301.6 - b["median"] - m["geometric_bearing"], 2),
        difference_in_sd=round((301.6 - b["median"] - m["geometric_bearing"]) / float(np.hypot(0.75, b["trimmed_sd"])), 2))
    (scan.RES / "bulletin.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def floor():
    """How small do catalogued events get around the fix, and was anything located there on 8 March 2014?"""
    box = (-5, 10, 60, 76)

    def cat(name, d0, d1):
        p = dict(request="COMPREHENSIVE", out_format="CATCSV", searchshape="RECT", bot_lat=box[0], top_lat=box[1],
                 left_lon=box[2], right_lon=box[3], start_year=d0.year, start_month=d0.month, start_day=d0.day,
                 start_time="00:00:00", end_year=d1.year, end_month=d1.month, end_day=d1.day, end_time="00:00:00")
        rows = []
        for line in get(name, p).splitlines():
            c = [x.strip() for x in line.split(",")]
            if len(c) > 6 and c[0].isdigit():
                rows.append(dict(date=c[3], time=c[4], lat=c[5], lon=c[6], magtype=c[10] if len(c) > 10 else "",
                                 mag=c[11] if len(c) > 11 else ""))
        return rows

    near = cat("cat_nomag_20140306_20140310.txt", dt.datetime(2014, 3, 6), dt.datetime(2014, 3, 10))
    two = cat("cat_nomag_2013_2014.txt", dt.datetime(2013, 3, 1), dt.datetime(2015, 3, 1))
    mags = sorted(float(r["mag"]) for r in two if r["mag"])
    out = dict(box_lat_lon=box, events_6_to_10_march_2014=near,
               two_years=dict(events=len(two), with_magnitude=len(mags), smallest_five=mags[:5],
                              below_4_0=sum(m < 4.0 for m in mags), below_3_5=sum(m < 3.5 for m in mags)))
    (scan.RES / "catalogue_floor.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    import sys
    floor() if sys.argv[1:] == ["floor"] else main()
