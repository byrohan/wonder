"""Official messages of the 1937 search, from R. Jacobson's database on tighar.org.

Each record in the MSG files sits between two long ruled lines. It holds the
message text once, followed by a short rule and "Dztzf <GMT time><sender>",
then the same text again for each archive copy. records() returns one entry per
record, with the text and the time that belong to it.
"""
import os
import re

import pymupdf
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "jacobson")
BASE = "https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/"


def records(*names):
    """[{gmt 'YYYYMMDDHHMM', from, text}] for the named files (e.g. 'MSG8.PDF'), in time order."""
    os.makedirs(DATA, exist_ok=True)
    out = []
    for name in names:
        p = os.path.join(DATA, name)
        if not os.path.exists(p):
            r = requests.get(BASE + name, headers={"User-Agent": "research-script/1.0"}, timeout=180)
            r.raise_for_status()
            open(p, "wb").write(r.content)
        t = re.sub(r"\s+", " ", "\n".join(pg.get_text() for pg in pymupdf.open(p)))
        for blk in re.split(r"_{60,}", t):
            m = re.search(r"Text: (.*?)_{5,}\s*Dztzf (\w{12})(\w*)", blk)
            if not m or not m.group(2).isdigit():
                continue
            txt = re.sub(r"Edited and Compiled by R\. Jacobson Page \d+", "", m.group(1))
            out.append({"gmt": m.group(2), "from": m.group(3), "text": re.sub(r"\s+", " ", txt).strip()})
    return sorted(out, key=lambda r: r["gmt"])
