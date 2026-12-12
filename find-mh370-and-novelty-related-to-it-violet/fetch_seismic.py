"""Fetch open broadband seismometer data around the loss of MH370.

Source: EarthScope (IRIS) FDSN dataselect web service, public, no login.
One request per station-day, sequential with a pause, so the server is not hammered.
Files go to data/ (git-ignored). Re-running skips files already present.

    python fetch_seismic.py            # 5-11 March 2014, vertical components
    python fetch_seismic.py --horiz    # also horizontals: 8 March everywhere, whole week at KAAM
"""
import argparse
import datetime as dt
import pathlib
import ssl
import time
import urllib.error
import urllib.request

BASE = "https://service.earthscope.org/fdsnws/dataselect/1/query"
DATA = pathlib.Path(__file__).parent / "data"
try:  # python.org builds on macOS ship without a CA bundle
    import certifi
    CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    CTX = ssl.create_default_context()

# net, sta, loc, vertical channel, horizontals, lat, lon, note
STATIONS = [
    ("G", "AIS", "00", "BHZ", ("BHN", "BHE"), -37.79635, 77.569186, "Amsterdam Island"),
    ("II", "COCO", "10", "BHZ", ("BH1", "BH2"), -12.1901, 96.8349, "Cocos (Keeling)"),
    ("AU", "XMIS", "--", "BHZ", ("BHN", "BHE"), -10.4807, 105.652, "Christmas Island"),
    ("AU", "XMI", "--", "BHZ", ("BHN", "BHE"), -10.4501, 105.6884, "Christmas Island airport"),
    ("II", "DGAR", "00", "BHZ", ("BH1", "BH2"), -7.4121, 72.4525, "Diego Garcia"),
    ("G", "RER", "00", "BHZ", ("BHN", "BHE"), -21.1712, 55.73986, "La Reunion"),
    ("G", "PAF", "00", "BHZ", ("BHN", "BHE"), -49.351, 70.210708, "Kerguelen"),
    ("AU", "NWAO", "--", "BHZ", ("BHN", "BHE"), -32.9277, 117.239, "Narrogin, WA (mainland)"),
    # nearest open stations to the Carlsberg Ridge / Chagos-Laccadive Ridge
    ("GE", "KAAM", "--", "BHZ", ("BHN", "BHE"), 0.49264, 72.994858, "Kaadhehdhoo, Maldives (GEOFON)"),
    ("II", "MSEY", "00", "BHZ", ("BH1", "BH2"), -4.6737, 55.4792, "Mahe, Seychelles"),
    ("II", "PALK", "10", "BHZ", ("BH1", "BH2"), 7.2728, 80.7022, "Pallekele, Sri Lanka"),
    # second, range-sensitive receiver for the HA01 signal (GE.HMDM, north Maldives, has no data that week)
    ("IN", "MNC", "--", "HHZ", ("HHN", "HHE"), 8.281517, 73.059799, "Minicoy, Lakshadweep (IMD, via EarthScope)"),
]
# GEOFON hosts its own network; everything else comes from EarthScope
BASES = {"GE": "https://geofon.gfz-potsdam.de/fdsnws/dataselect/1/query"}
DAYS = [dt.date(2014, 3, d) for d in range(5, 12)]


def fetch(net, sta, loc, cha, day):
    out = DATA / f"{net}.{sta}.{loc.replace('-', '')}.{cha}.{day:%Y%m%d}.mseed"
    if out.exists() and out.stat().st_size > 0:
        return out, "cached"
    t0 = dt.datetime.combine(day, dt.time())
    t1 = t0 + dt.timedelta(days=1)
    url = (f"{BASES.get(net, BASE)}?net={net}&sta={sta}&loc={loc}&cha={cha}"
           f"&starttime={t0:%Y-%m-%dT%H:%M:%S}&endtime={t1:%Y-%m-%dT%H:%M:%S}")
    req = urllib.request.Request(url, headers={"User-Agent": "wonder-mh370-seismic/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=180, context=CTX) as r:
                if r.status == 204:
                    return out, "no data"
                body = r.read()
            if not body:
                return out, "no data"
            out.write_bytes(body)
            return out, f"{len(body)/1e6:.2f} MB"
        except urllib.error.HTTPError as e:
            if e.code in (204, 404):
                return out, "no data"
            time.sleep(5 * (attempt + 1))
        except Exception:
            time.sleep(5 * (attempt + 1))
    return out, "failed"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--horiz", action="store_true")
    a = ap.parse_args()
    DATA.mkdir(exist_ok=True)
    for net, sta, loc, z, hs, *_ in STATIONS:
        for day in DAYS:
            print(net, sta, z, day, fetch(net, sta, loc, z, day)[1], flush=True)
            time.sleep(0.5)
        if a.horiz:
            # 8 March everywhere; the whole week at KAAM (burst population for polar.py)
            for day in (DAYS if sta == "KAAM" else [DAYS[3]]):
                for h in hs:
                    print(net, sta, h, day, fetch(net, sta, loc, h, day)[1], flush=True)
                    time.sleep(0.5)
