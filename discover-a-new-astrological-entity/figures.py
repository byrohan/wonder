"""Rank star-polygon figures traced by successive conjunctions of each planet pair.

For a pair's event sequence (longitudes L_i at times t_i), n successive
events form a figure {n/k} when n*step ~= k*360 deg. The figure then repeats
with every n events, rotating by d_i = L_{i+n} - L_i (wrapped). We measure,
over all i inside 1850-2150 (DE440s):
  drift      mean d_i, converted to degrees per century (tropical zodiac)
  wobble     standard deviation of d_i (orbital eccentricity makes the
             returns uneven)
  irregular  worst deviation of the n sorted vertex gaps from 360/n,
             averaged over all windows of n events
  halflife   centuries for the figure to rotate by half a vertex spacing
             (180/n deg): the figure stays recognisable this long
Figures need gcd(n,k)=1 (otherwise they repeat a smaller figure) and at
least 4 measured returns.
"""
import csv
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def load_events():
    ev = defaultdict(list)
    with open(os.path.join(HERE, "out", "events.csv")) as f:
        for r in csv.DictReader(f):
            ev[(r["body_a"], r["body_b"], r["kind"])].append((float(r["jd_tt"]), float(r["lon_deg"])))
    return {k: np.array(sorted(v)) for k, v in ev.items()}


def figures(ev, nmax=60, min_returns=4):
    out = []
    for key, arr in ev.items():
        t, L = arr[:, 0], arr[:, 1]
        m = len(t)
        if m < 3:
            continue
        step = np.median(wrap(np.diff(L)) % 360.0)
        syn = np.median(np.diff(t)) / 365.25
        for n in range(1, nmax + 1):
            if m - n < min_returns:
                break
            k = int(round(n * step / 360.0)) % n if n > 1 else 0
            if n > 1 and math.gcd(n, k) != 1:
                continue
            d = wrap(L[n:] - L[:-n])
            span = (t[n:] - t[:-n]) / 36525.0  # centuries per return
            drift_c = float(np.mean(d) / np.mean(span))
            wob = float(np.std(d))
            # polygon irregularity
            irr = []
            for i in range(0, m - n + 1, max(1, (m - n + 1) // 40)):
                v = np.sort(L[i:i + n])
                gaps = np.diff(np.concatenate([v, [v[0] + 360.0]]))
                irr.append(np.max(np.abs(gaps - 360.0 / n)))
            irr = float(np.mean(irr)) if n > 1 else 0.0
            half = (180.0 / n) / abs(drift_c) if drift_c != 0 else float("inf")
            out.append(dict(a=key[0], b=key[1], kind=key[2], n=n, k=k,
                            period_yr=n * syn, drift_deg_per_century=drift_c,
                            wobble_deg=wob, irregular_deg=irr,
                            halflife_centuries=half, returns=m - n))
    return out


def main():
    ev = load_events()
    figs = figures(ev)
    with open(os.path.join(HERE, "out", "figures.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(figs[0].keys()))
        w.writeheader()
        for r in figs:
            w.writerow(r)
    # For each pair/kind keep figures with small vertex count that are
    # regular (irregular < 1/4 of the spacing) and print the best by halflife.
    good = [r for r in figs if r["n"] >= 2 and r["irregular_deg"] < 0.25 * 360 / r["n"] and r["wobble_deg"] < 0.25 * 360 / r["n"]]
    good.sort(key=lambda r: -r["halflife_centuries"])
    print(f"{'pair':18s} {'kind':4s} {'{n/k}':8s} {'period y':>9s} {'drift/c':>8s} {'wobble':>7s} {'irreg':>6s} {'half-life c':>11s} {'returns':>7s}")
    for r in good[:int(sys.argv[1]) if len(sys.argv) > 1 else 40]:
        print(f"{r['a'] + '-' + r['b']:18s} {r['kind']:4s} {'{%d/%d}' % (r['n'], r['k']):8s} {r['period_yr']:9.2f} {r['drift_deg_per_century']:8.2f} {r['wobble_deg']:7.2f} {r['irregular_deg']:6.2f} {r['halflife_centuries']:11.1f} {r['returns']:7d}")


if __name__ == "__main__":
    main()
