"""Figures traced by Neptune-TNO conjunctions (from out/nbody_conjunctions.csv).

For each body and each vertex count n (1..14), split the conjunction sequence
into n interleaved tracks (every n-th conjunction) and measure how far each
track wanders over the 40,000-year integration. A resonance-held figure is
one whose worst track excursion is a small fraction of the vertex spacing
360/n. Prints the best n per body and, for the held ones, the vertex centres
(J2000 ecliptic) and the figure's period.
"""
import csv, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "out", "nbody_conjunctions.csv"))))
S = ["Ari", "Tau", "Gem", "Can", "Leo", "Vir", "Lib", "Sco", "Sag", "Cap", "Aqu", "Pis"]
for b in dict.fromkeys(r["body"] for r in rows):
    y = np.array([float(r["year"]) for r in rows if r["body"] == b])
    L = np.array([float(r["lon_J2000_deg"]) for r in rows if r["body"] == b])
    best = None
    for n in range(1, 15):
        exc = [np.ptp(np.degrees(np.unwrap(np.radians(L[j::n])))) for j in range(n)]
        frac = max(exc) / (360 / n)
        if best is None or frac < best[2]:
            best = (n, max(exc), frac)
    n, m, frac = best
    held = frac < 0.5
    print(f"{b:9s} n={n:2d}  worst vertex excursion {m:6.1f} deg = {100 * frac:5.1f}% of spacing  "
          f"period {n * np.mean(np.diff(y)):7.0f} y  {'HELD' if held else 'not held'}")
    if held and n > 1:
        cen = sorted((np.degrees(np.angle(np.exp(1j * np.radians(L[j::n])).mean())) % 360, j) for j in range(n))
        print("          vertex centres (J2000): " + ", ".join(f"{c:.1f}" for c, _ in cen))
        # the most recent conjunction in each track
        for c, j in cen:
            k = np.where(np.arange(len(L)) % n == j)[0]
            k = k[np.argmin(np.abs(y[k] - 2000))]
            print(f"          track {j}: nearest conjunction {y[k]:7.0f} at {L[k]:6.1f} J2000")
