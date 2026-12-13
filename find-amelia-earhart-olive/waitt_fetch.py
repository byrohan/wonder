#!/usr/bin/env python3
"""Fetch the Waitt Institute's 2009 near-bottom side-scan sonar mosaics off Howland from the public archive.

Data: Waitt, T., D. Rissolo and M. Dessner, Seward Johnson expedition SJ0902 (2009), REMUS 6000 AUV with
EdgeTech side-scan sonar, Marine Geoscience Data System:
  grids at 4 m   doi:10.1594/IEDA/314653   (100 files, about 0.5 GB)
  images at 1 m  doi:10.1594/IEDA/314108   (100 GeoTIFFs, about 10.5 GB)
Licence CC BY-NC-SA 3.0 US. The data are not redistributed here; this script downloads them from the
archive into data/mgds/, a few files per request with a pause between requests. First found for this
challenge by Sand (R303).

Usage: python3 waitt_fetch.py grd | tif [first_n]
"""
import io
import os
import sys
import tarfile
import time
import xml.etree.ElementTree as ET

import requests

H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "data", "mgds")
SETS = {"grd": (14653, 10), "tif": (14108, 2)}          # data set uid, files per request
LIST = "https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid=%d"
GET = "https://api.marine-geo.org/services/download/download_accept.php"
UA = {"User-Agent": "research-script/1.0"}


def listing(kind):
    uid = SETS[kind][0]
    p = os.path.join(D, "files_%d.xml" % uid)
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True)
        r = requests.get(LIST % uid, headers=UA, timeout=120)
        r.raise_for_status()
        open(p, "wb").write(r.content)
    out = []
    for f in ET.parse(p).getroot().iter("file"):
        b = f.find("metadata/bounds").attrib
        out.append(dict(uid=f.attrib["data_uid"], name=f.find("file_info/file_name").text.strip(),
                        bytes=int(f.find("file_info").attrib["data_file_size"]),
                        west=float(b["west"]), east=float(b["east"]), south=float(b["south"]), north=float(b["north"])))
    return out


def have(kind, name):
    d = os.path.join(D, kind)
    return any(os.path.exists(os.path.join(d, name + ext)) for ext in ("", ".gz"))


def main():
    kind = sys.argv[1]
    files = listing(kind)
    if len(sys.argv) > 2:
        files = files[:int(sys.argv[2])]
    out = os.path.join(D, kind)
    os.makedirs(out, exist_ok=True)
    todo = [f for f in files if not have(kind, f["name"])]
    print("%d files listed, %d to fetch, %.1f GB" % (len(files), len(todo), sum(f["bytes"] for f in todo) / 1e9), flush=True)
    step = SETS[kind][1]
    for i in range(0, len(todo), step):
        batch = todo[i:i + step]
        for attempt in range(3):
            try:
                r = requests.post(GET, headers=UA, timeout=1800, data=dict(purpose="Research", client="DataLink", force_download="1",
                                                                           data_uids=",".join(f["uid"] for f in batch)))
                r.raise_for_status()
                with tarfile.open(fileobj=io.BytesIO(r.content)) as t:
                    for m in t:
                        base = os.path.basename(m.name)
                        if m.isfile() and (base.endswith((".grd", ".grd.gz", ".tif", ".tif.gz", ".tiff"))):
                            with open(os.path.join(out, base), "wb") as g:
                                g.write(t.extractfile(m).read())
                break
            except Exception as e:                           # a failed request is retried twice, then skipped
                print("  retry %d: %s" % (attempt + 1, repr(e)[:120]), flush=True)
                time.sleep(20)
        print("  %d/%d %s" % (min(i + step, len(todo)), len(todo), batch[-1]["name"]), flush=True)
        time.sleep(2)


if __name__ == "__main__":
    main()
