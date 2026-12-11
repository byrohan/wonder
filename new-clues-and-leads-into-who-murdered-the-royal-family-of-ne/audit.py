"""Check the documentary locators behind a hand-coded historical source audit."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import NamedTemporaryFile
import unicodedata

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent


class VisibleText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []
        self.hidden = 0

    def handle_starttag(self, tag, attrs):
        if tag in {"script", "style", "template"}:
            self.hidden += 1

    def handle_endtag(self, tag):
        if tag in {"script", "style", "template"} and self.hidden:
            self.hidden -= 1

    def handle_data(self, data):
        if not self.hidden:
            self.parts.append(data)


def words(text):
    # Keep combining marks, including Devanagari vowel signs. Treat punctuation
    # and line breaks as boundaries so typesetting changes rarely break a match.
    text = unicodedata.normalize("NFKC", text).casefold()
    return "".join(c if unicodedata.category(c)[0] in "LMN" else " " for c in text).split()


def digest(tokens):
    return sha256(" ".join(tokens).encode()).hexdigest()


def fetch(cache, key, source):
    path = cache / (key + "." + source["format"])
    if not path.exists():
        cache.mkdir(exist_ok=True, parents=True)
        with NamedTemporaryFile(dir=cache, delete=False) as handle:
            temp = Path(handle.name)
        try:
            # The BBC's 2001 archive serves its original public pages over HTTP.
            protocols = "=http,https" if source["url"].startswith("http://") else "=https"
            subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                            "--proto", protocols, "--proto-redir", "=https",
                            "--connect-timeout", "20", "--max-time", "300", "--retry", "2",
                            "--max-filesize", "75000000", "--output", str(temp), source["url"]],
                           check=True)
            check_file(temp, source)
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)
    check_file(path, source)
    return path


def check_file(path, source):
    if "sha256" in source and sha256(path.read_bytes()).hexdigest() != source["sha256"]:
        raise ValueError(f"{path.name}: file differs from the reference edition")


@lru_cache(maxsize=8)
def pdf(path):
    return PdfReader(path)


@lru_cache(maxsize=64)
def page_tokens(path, page):
    if path.suffix == ".pdf":
        text = pdf(path).pages[page - 1].extract_text()
    else:
        data = path.read_bytes()
        try:
            html = data.decode("utf-8-sig")
        except UnicodeDecodeError:
            html = data.decode("windows-1252", errors="replace")
        parser = VisibleText()
        parser.feed(html)
        text = " ".join(parser.parts)
    return words(text)


@lru_cache(maxsize=80)
def window_index(path, page, width):
    tokens = page_tokens(path, page)
    index = {}
    for i in range(len(tokens) - width + 1):
        index.setdefault(digest(tokens[i:i + width]), []).append(i)
    return index


def verify_row(path, row, show):
    page = row.get("page", 1)
    width = row["words"]
    hits = window_index(path, page, width).get(row["digest"], [])
    if len(hits) != 1:
        raise ValueError(f"{row['id']}: expected one matching passage, got {len(hits)}")
    locator = f"PDF p.{page}" if path.suffix == ".pdf" else "HTML"
    print(f"{row['id']:7} {row['person']:<24} {row['class']:<26} {row['source']} {locator}")
    if show:
        i = hits[0]
        tokens = page_tokens(path, page)
        print("        " + " ".join(tokens[max(i-10, 0):i+width+10]))
        print("        " + row["observation"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=sorted(p.stem for p in (ROOT / "studies").glob("*.json")))
    parser.add_argument("--cache", type=Path, default=ROOT / ".sources")
    parser.add_argument("--show", action="store_true", help="display local context around each match")
    args = parser.parse_args()
    sources = json.loads((ROOT / "sources.json").read_text())
    rows = json.loads((ROOT / "studies" / (args.study + ".json")).read_text())
    counts = Counter()
    seen = set()
    paths = {}
    for row in rows:
        key = row["source"]
        if row["id"] in seen or not re.fullmatch(r"[a-z0-9_]+", key):
            raise ValueError(f"invalid or duplicated record: {row['id']}")
        seen.add(row["id"])
        if key not in paths:
            paths[key] = fetch(args.cache, key, sources[key])
        verify_row(paths[key], row, args.show)
        counts[row["class"]] += 1
    print(f"Verified {sum(counts.values())} passage locators in {len(paths)} documents.")
    for label, n in sorted(counts.items()):
        print(f"  {label}: {n}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
