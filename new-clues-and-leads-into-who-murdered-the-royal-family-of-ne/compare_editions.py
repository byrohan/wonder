"""Rank text matches for a disputed speaker heading in two Nepali editions."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import re
import sys

from audit import ROOT, fetch, pdf

# Each entry begins at a visibly printed interview heading. PDF and extracted
# line numbers are one-based, for the pinned files and pypdf in requirements.txt.
STARTS = [
    ("Komal", 15, 7), ("Helen", 15, 25), ("Shoba", 16, 28), ("Paras", 17, 36),
    ("Himani", 21, 21), ("Puja", 21, 49), ("Sitashma", 22, 16), ("Dilasha", 22, 50),
    ("Prerana", 23, 15), ("Gorakh", 23, 45), ("Rabi", 24, 24), ("Maheswor", 26, 43),
    ("Ketaki", 29, 15), ("Rajiv", 31, 7),
]
END = (32, 4)
# Answer text only from Saptahik p. 7. Four blocks are delimited by headings.
# For controls with long interviews, use one answer or its start.
QUERIES = {
    "Helen": [(11, 131)],
    "Komal": [(154, 171)],
    "Prerana": [(179, 202), (204, 207)],
    "Rajiv": [(216, 310)],
}


@lru_cache
def lines(path, page):
    return pdf(path).pages[page - 1].extract_text().splitlines()


def glyphs(text):
    # In Preeti and Kantipur, ASCII punctuation often *is* a Nepali letter.
    # Retain it and normalize only space and repeated editorial gap markers.
    text = text.replace("Downloaded from PahiloPost.com", "")
    text = re.sub(r"\.{2,}|={2,}|…+", " ", text)
    return "".join(text.split())


def sample(path, start, stop):
    first_page, heading_line = start
    last_page, next_heading_line = stop
    sections = []
    for page in range(first_page, last_page + 1):
        first = heading_line if page == first_page else 0
        last = next_heading_line - 1 if page == last_page else None
        sections.extend(lines(path, page)[first:last])
    return glyphs(" ".join(sections))


def grams(text, width):
    return {text[i:i+width] for i in range(len(text)-width+1)}


def rankings(query, candidate_sets, width):
    pieces = grams(query, width)
    if not pieces:
        raise ValueError("empty query")
    return sorted(((len(pieces & items) / len(pieces), name) for name, items in candidate_sets.items()),
                  reverse=True)


def compare(cache, sensitivity=False):
    sources = json.loads((ROOT / "sources.json").read_text())
    old = fetch(cache, "durbar", sources["durbar"])
    news = fetch(cache, "saptahik", sources["saptahik"])
    stops = [(p, n) for _, p, n in STARTS[1:]] + [END]
    candidates = {name: sample(old, (page, line), end)
                  for (name, page, line), end in zip(STARTS, stops)}
    print("Saptahik p. 7 heading | width | best 2016 section | coverage | runner-up | coverage")
    for width in (7, 12, 20):
        index = {name: grams(body, width) for name, body in candidates.items()}
        for label, spans in QUERIES.items():
            query = glyphs(" ".join(line for a,b in spans for line in lines(news,7)[a-1:b]))
            variants = [("full",query)]
            if sensitivity and label == "Prerana":
                middle = len(query)//2
                variants.extend([("first half",query[:middle]), ("last half",query[middle:])])
            for part, segment in variants:
                matches = rankings(segment, index, width)
                (a,first),(b,second) = matches[:2]
                suffix = f" ({part})" if part != "full" else ""
                print(f"{label + suffix:22} {width:3}   {first:15} {a:7.1%}    {second:12} {b:7.1%}")
                expected = "Puja" if label == "Prerana" else label
                if first != expected or a <= b:
                    raise ValueError(f"the reference ranking did not reproduce for {label}, width {width}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / ".sources")
    p.add_argument("--sensitivity", action="store_true", help="also rank the two halves of the disputed passage")
    args = p.parse_args()
    try:
        compare(args.cache, args.sensitivity)
    except (OSError, ValueError) as exc:
        sys.exit(str(exc))
