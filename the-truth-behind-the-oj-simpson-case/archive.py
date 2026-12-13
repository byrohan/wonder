"""Small, polite, cached reader for public text transcripts. Python 3.10+."""
from __future__ import annotations
from pathlib import Path
import hashlib, html, os, re, time
from urllib.request import Request, urlopen

BASE = "https://walraven.org/simpson/"
CACHE = Path(os.environ.get("TRIAL_CACHE", ".cache"))
_last = 0.0

def fetch(doc, delay=5.0):
    global _last
    if not re.fullmatch(r"[a-z0-9_-]+", doc):
        raise ValueError(doc)
    CACHE.mkdir(parents=True, exist_ok=True)
    target = CACHE / (doc + ".html")
    if not target.exists():
        time.sleep(max(0, _last + max(4, delay) - time.monotonic()))
        req = Request(BASE + target.name, headers={"User-Agent": "PublicTranscriptTimingStudy/1.0 (cached, serial requests)"})
        try:
            with urlopen(req, timeout=45) as r:
                data = r.read(5_000_001)
                if len(data) > 5_000_000 or b'<html' not in data.lower():
                    raise ValueError(f"Unexpected response for {doc}")
        finally:
            _last = time.monotonic()
        temp = target.with_suffix(".tmp")
        temp.write_bytes(data)
        temp.replace(target)
    return target.read_bytes()

def sha(data):
    return hashlib.sha256(data).hexdigest()

def clean(raw):
    return ' '.join(html.unescape(re.sub('<[^>]*>', ' ', raw)).split())

def lines(doc):
    return [clean(x) for x in fetch(doc).decode("cp1252", errors="replace").split('\n')]

def excerpt(doc, a, b):
    return ' '.join(filter(None, lines(doc)[a-1:b]))

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("doc", help="filename without .html")
    p.add_argument("start", type=int, nargs="?", default=1)
    p.add_argument("end", type=int, nargs="?")
    args = p.parse_args()
    for n, s in enumerate(lines(args.doc), 1):
        if args.start <= n and (not args.end or n <= args.end) and s:
            print(n, s)
