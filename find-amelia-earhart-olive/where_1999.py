#!/usr/bin/env python3
"""A sonar survey that is on no chart: 1999, north-west of Howland.

In 1999 Dana Timmer and Guy Zajonc paid Williamson & Associates for a deep-towed sonar survey north-west of
Howland, laid out from Elgen Long's reckoning.  One account gives 2,000 square statute miles (1,510 sq nm),
another about 600 (450 sq nm).  It reported a target that was never revisited.  Its outline is not public and
the Nauticos/Waitt chart does not show it.  This asks the bounded question of section 67 again: over every
rectangle of that size lying in the quarter north and west of Howland within 100 nm, how much of what remains
on the map of section 75 is inside?

    python3 where_1999.py        # out/where_1999.json

Rectangles are tried both square to the compass and square to the 157/337 line.
"""
import json
import os

import numpy as np

import where

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
AREAS = {"2,000 square statute miles": 1510.0, "600 square statute miles": 453.0}
PDS = (0.9, 0.5)          # a 1999 wide-swath sonar on sediment; half that as a low case


def main():
    z = np.load(os.path.join(O, "where_final_outline.npz"))
    a = z["after"].astype(float)
    a /= a.sum()
    fs = z["found_share"].astype(float)
    xe, ye = z["x_edges_nm"], z["y_edges_nm"]
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    XX, YY = np.meshgrid(xc, yc)
    al, ac = where.to_line(XX, YY)
    quarter = (XX <= 5) & (YY >= -5) & (np.hypot(XX, YY) <= 100)
    res = dict(map_share_in_the_quarter=round(float(a[quarter].sum()), 3), areas={})
    rim = (al >= 60) & (al <= 100) & (np.abs(ac) <= 30)
    for name, area in AREAS.items():
        rows = []
        for frame, (U, V) in (("compass", (XX, YY)), ("line", (ac, al))):
            for w in np.arange(16.0, 81.0, 4.0):
                h = area / w
                if h < 12 or h > 110:
                    continue
                for u0 in np.arange(U[quarter].min(), U[quarter].max() - w + 0.1, 4.0):
                    for v0 in np.arange(V[quarter].min(), V[quarter].max() - h + 0.1, 4.0):
                        m = (U >= u0) & (U < u0 + w) & (V >= v0) & (V < v0 + h)
                        if (m & ~quarter).sum() > 0.1 * m.sum():
                            continue
                        rows.append((float(a[m].sum()), float(a[m & rim].sum()), float(fs[m].mean() > 0.3), float((fs[m] > 0.3).mean()), frame, w, h, u0, v0))
        r = np.array([x[:4] for x in rows])
        b = int(np.argmax(r[:, 0]))
        # rectangles that lie mostly on ground the later surveys covered anyway
        on = r[:, 3] >= 0.8
        res["areas"][name] = dict(
            sq_nm=area, rectangles=len(rows),
            share_of_what_remains_inside=dict(least=round(float(r[:, 0].min()), 4), median=round(float(np.median(r[:, 0])), 4),
                                              ninety_fifth=round(float(np.quantile(r[:, 0], 0.95)), 4), most=round(float(r[b, 0]), 4)),
            the_worst_rectangle=dict(frame=rows[b][4], width_nm=rows[b][5], length_nm=round(rows[b][6], 1), from_nm=[rows[b][7], rows[b][8]],
                                     share_of_it_on_ground_later_surveyed=round(rows[b][3], 2), north_west_rim_inside=round(rows[b][1], 4)),
            if_four_fifths_of_it_was_later_resurveyed=dict(share_of_rectangles=round(float(on.mean()), 3), most=round(float(r[on, 0].max()), 4) if on.any() else None),
            taken_from_the_map_at_most={"detection %.1f" % pd: round(float(r[b, 0] * pd), 4) for pd in PDS},
            taken_at_the_median={"detection %.1f" % pd: round(float(np.median(r[:, 0]) * pd), 4) for pd in PDS})
    json.dump(res, open(os.path.join(O, "where_1999.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
