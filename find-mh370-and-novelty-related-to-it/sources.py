"""Fetch and validate only public data. Never execute downloaded code."""
from pathlib import Path
import hashlib
import json
import time

import requests

DATA = Path("data")
OUT = Path("results")
REV = "48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874"
MAP = f"https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/{REV}/layers/"
LAYER = "atsb-2014-2017-"
FILES = [LAYER + s for s in ("gaps", "all-coverage", "auv-sss-traced", "sas-dhj-traced", "sas-gophoenix-traced", "deeptow-sss")]
FILES += ["arc7", "oi-2018-coverage-traced", "oi-2018-sites", "oi-2025-zone"]

def retrieve(url, filename, sha=None, size_limit=30_000_000):
    path = DATA / filename
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".part")
        for attempt in range(4):
            try:
                print(f"Fetching {filename}", flush=True)
                with requests.get(url, stream=True, timeout=(15, 90)) as response:
                    response.raise_for_status()
                    with tmp.open("wb") as handle:
                        for chunk in response.iter_content(256*1024):
                            if handle.tell()+len(chunk)>size_limit:
                                raise ValueError("Data exceeds expected size")
                            handle.write(chunk)
                if sha and digest(tmp)!=sha:
                    raise ValueError("Source checksum changed: "+filename)
                tmp.replace(path)
                break
            except requests.RequestException:
                if attempt==3:
                    raise
                time.sleep(3*2**attempt)
        time.sleep(0.45)
    if sha and digest(path)!=sha:
        raise ValueError("Unexpected checksum: "+filename)
    return path

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def features(name):
    file = name + ".geojson"
    return json.loads(retrieve(MAP+file, file).read_text())["features"]

if __name__ == "__main__":
    for name in FILES:
        fs = features(name)
        print(name, len(fs), fs[0]["geometry"]["type"], str(fs[0]["properties"])[:425])
    print({f.name:digest(f) for f in sorted(DATA.glob("*.geojson"))})
