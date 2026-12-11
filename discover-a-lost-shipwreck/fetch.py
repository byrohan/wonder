"""Fetch public source files, serially, and record sizes and SHA-256 digests."""
import argparse
import hashlib
import json
import os
import time
import zipfile
from pathlib import Path
from urllib.parse import urlparse

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

CACHE = Path(os.getenv("WRECK_CACHE", "cache"))
GSI = "https://gsi.geodata.gov.ie"
UKHO = "https://datahub.admiralty.co.uk/portal/sharing/rest/content/items/60c0908526b844a68494c038a457e1a7/data"
WRECK = GSI + "/downloads/Marine/Data/Downloads/Shapefiles/IE_GSI_MI_Shipwrecks_IE_Waters_WGS84_LAT.zip"
LEGS = GSI + "/server/rest/services/Marine/IE_GSI_MI_Marine_Download_Seabed_Survey_Leg_Data_IE_Waters_WGS84/FeatureServer/0/query"
NMS = "https://services3.arcgis.com/ArIWe98F0BECP9pn/arcgis/rest/services/Wrecks/FeatureServer/3/query"
QUERY = dict(where="1=1", outFields="*", returnGeometry="false", f="json")
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(
    total=3, backoff_factor=3, status_forcelist=[429, 500, 502, 503, 504])))


def get(name, url, params=None):
    CACHE.mkdir(parents=True, exist_ok=True)
    out = CACHE / name
    if not out.is_file():
        temp = out.with_suffix(".part")
        time.sleep(1)
        print("Fetching", name, flush=True)
        limit = int(15e9) - sum(p.stat().st_size for p in CACHE.rglob("*")
                                if p.is_file() and p != temp)
        # Resume only within this call and only when an unchanged server
        # validator and a matching Content-Range identify the same object.
        offset = 0
        validator = None
        for attempt in range(3):
            headers = {}
            if offset and validator:
                headers = {'Range': f'bytes={offset}-', 'If-Range': validator}
            try:
                with session.get(url, params=params, stream=True, timeout=(30, 180),
                                 headers=headers) as r:
                    r.raise_for_status()
                    if r.status_code==206:
                        if not headers or not r.headers.get('Content-Range','').startswith(f'bytes {offset}-'):
                            raise ValueError("Unexpected range")
                    else:
                        offset = 0
                    validator = r.headers.get('ETag') or r.headers.get('Last-Modified')
                    if offset+int(r.headers.get("Content-Length", 0)) > limit:
                        raise RuntimeError("Cache limit, remove processed survey downloads first")
                    with temp.open("ab" if offset else "wb") as f:
                        for chunk in r.iter_content(1 << 20):
                            offset += len(chunk)
                            if offset > limit:
                                raise RuntimeError("Cache limit")
                            f.write(chunk)
                break
            except (requests.exceptions.ConnectionError,requests.exceptions.ChunkedEncodingError):
                if attempt==2 or not validator or not offset:
                    raise
                time.sleep(10*(attempt+1))
        if name.endswith(".json"):
            d = json.loads(temp.read_bytes())
            if "error" in d or d.get("exceededTransferLimit") or not d.get("features"):
                raise ValueError("Incomplete API response: " + str(d.get("error", "")))
        elif not zipfile.is_zipfile(temp):
            raise ValueError("Expected a ZIP archive")
        temp.rename(out)
    with out.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    print(name, out.stat().st_size, digest, flush=True)
    return out


def catalog():
    p = get("legs.json", LEGS, QUERY)
    return {row["attributes"]["SURVEY_ID"]: row["attributes"]
            for row in json.loads(p.read_bytes())["features"]}


def download(legs, field, survey):
    url = legs[survey][field]
    if not url.startswith(GSI + "/downloads/Marine/") or not url.lower().endswith(".zip"):
        raise ValueError(f"No GSI ZIP for {survey} {field}")
    return get(Path(urlparse(url).path).name, url)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("surveys", nargs="*")
    parser.add_argument("--backscatter", action="store_true")
    args = parser.parse_args()
    legs = catalog()
    get("gsi.zip", WRECK)
    get("nms.json", NMS, dict(QUERY, orderByFields="OBJECTID", resultRecordCount=4000))
    get("wrecks.raw", UKHO)
    for survey in args.surveys:
        download(legs, "GRID_URL", survey)
        if args.backscatter:
            download(legs, "BS_URL", survey)
