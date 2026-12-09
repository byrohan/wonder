#!/usr/bin/env python3
"""Fetch the published optimum for n=200 from OEIS A003002 (b-file) and compare with best.txt.
This cites the upper bound; it does not prove it."""
import urllib.request
txt = urllib.request.urlopen("https://oeis.org/A003002/b003002.txt", timeout=30).read().decode()
val = {int(a): int(b) for a, b in (l.split()[:2] for l in txt.splitlines() if l.strip() and not l.startswith("#"))}
mine = len(open("best.txt").read().split())
print("OEIS A003002 a(200) =", val[200], "| best.txt size =", mine, "|", "matches the published optimum" if mine == val[200] else "differs")
