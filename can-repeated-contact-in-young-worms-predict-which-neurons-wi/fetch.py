"""Fetch only pinned public inputs. Check a SHA-256 digest before use."""
import argparse
import hashlib
import json
import os
import shutil
import ssl
import time
import urllib.request
from pathlib import Path

import certifi

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache" / "source"
REVISION = "0646af9d25896ae660f97d462eab2d67282f5625"
RAW = f"https://raw.githubusercontent.com/dwitvliet/nature2021/{REVISION}"

def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def fetch(local=None, manifest_name="source-sha256.json"):
    manifest = json.loads((ROOT / manifest_name).read_text())
    for name, digest in manifest.items():
        dest = CACHE / name
        if dest.is_file() and sha256(dest) == digest:
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".part")
        if local is not None:
            shutil.copyfile(Path(local) / name, tmp)
        else:
            for attempt in range(3):
                try:
                    request = urllib.request.Request(f"{RAW}/{name}", headers={"User-Agent": "wonder-contact-replication/1"})
                    context = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE") or certifi.where())
                    with urllib.request.urlopen(request, context=context, timeout=90) as response, tmp.open("wb") as stream:
                        shutil.copyfileobj(response, stream)
                    if sha256(tmp) != digest:
                        raise ValueError(f"Incomplete or unexpected file {name}")
                    break
                except (OSError, ValueError):
                    if attempt == 2:
                        raise
                    time.sleep(2 ** attempt)
        if sha256(tmp) != digest:
            raise ValueError(f"Input digest mismatch for {name}")
        tmp.replace(dest)
    print(f"Verified {len(manifest)} public inputs at {REVISION}.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local", help="Optional checkout of the pinned upstream repository")
    parser.add_argument("--manifest", default="source-sha256.json")
    args = parser.parse_args()
    fetch(args.local, args.manifest)
