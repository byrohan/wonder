#!/usr/bin/env python3
"""How much of the pooled map (section 61) could a search whose footprint is not public take away?

Deep Sea Vision reports about 5,200 square statute miles surveyed in late 2023 and 1,500 square nautical
miles more in 2024 (about 5,400 sq nm in all; the firm speaks of 7,700 square statute miles "cleared"),
with its 2024 sonar target, since found to be rock, "about 100 miles west of Howland". Nothing else about
where it looked is public. So this asks the map a bounded question: over every rectangle of that area
(sides north-south and east-west, 40 to 120 nm wide) that contains a point 87 nm (100 statute miles) from
Howland between west-south-west and west-north-west, how much of the remaining probability lies inside?

Writes out/where_other.json.  Needs out/where_pooled.npz (where_pooled.py).
"""
import json
import os

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
AREA = 5430.0          # sq nm: 5,200 sq statute miles (3,930 sq nm) and 1,500 sq nm
PD = 0.9


def main():
    z = np.load(os.path.join(O, "where_pooled.npz"))
    a = z["after"].astype(float)
    a /= a.sum()
    xe, ye = z["x_edges_nm"], z["y_edges_nm"]
    xc = (xe[:-1] + xe[1:]) / 2
    cs = np.pad(np.cumsum(np.cumsum(a, 0), 1), ((1, 0), (1, 0)))
    seen = z["found_share"] > 0.3
    cols = np.nonzero(seen.any(0))[0]
    west_edge = float(xe[cols.min()])

    def box(x0, x1, y0, y1):
        i0, i1 = np.searchsorted(xe, [x0, x1])
        j0, j1 = np.searchsorted(ye, [y0, y1])
        return float(cs[j1, i1] - cs[j0, i1] - cs[j1, i0] + cs[j0, i0])

    rows = []
    for area in (AREA, 5810.0, 3930.0):
        for w in range(40, 122, 4):
            h = area / w
            for x0 in np.arange(xe[0] + 2, xe[-1] - w - 2, 2.0):
                for y0 in np.arange(ye[0] + 2, ye[-1] - h - 2, 2.0):
                    rows.append((area, box(x0, x0 + w, y0, y0 + h), w, h, x0, y0))
    rows = np.array(rows)

    def holds(r, brg):               # does the rectangle contain the point 87 nm from Howland on this bearing?
        px, py = 87.0 * np.sin(np.radians(brg)), 87.0 * np.cos(np.radians(brg))
        return (r[:, 4] <= px) & (px <= r[:, 4] + r[:, 2]) & (r[:, 5] <= py) & (py <= r[:, 5] + r[:, 3])

    res = dict(area_sq_nm=AREA, chance_of_detection=PD, west_edge_of_published_coverage_nm=west_edge,
               remaining_probability_west_of={"%d nm" % d: round(float(a[:, xc < -d].sum()), 4) for d in (45, 60, 75, 87, 100)})
    for area in (AREA, 5810.0, 3930.0):
        r = rows[rows[:, 0] == area]
        inside = np.zeros(len(r), bool)
        for brg in range(250, 292, 4):
            inside |= holds(r, brg)
        c = r[inside]
        best, med = c[np.argmax(c[:, 1])], float(np.median(c[:, 1]))
        clear = c[c[:, 4] + c[:, 2] <= 0]      # lying wholly west of Howland's meridian
        apart = c[c[:, 4] + c[:, 2] <= west_edge + 4]    # not overlapping the published coverage at all
        res["%d sq nm" % area] = dict(
            rectangles_tried=int(len(c)),
            most_it_could_hold=round(float(best[1]), 4), that_rectangle=dict(width_nm=float(best[2]), height_nm=round(float(best[3]), 1), west_edge_nm=float(best[4]), south_edge_nm=float(best[5])),
            median_over_rectangles=round(med, 4), least=round(float(c[:, 1].min()), 4),
            most_if_wholly_west_of_Howland=round(float(clear[:, 1].max()), 4),
            most_if_clear_of_published_coverage=round(float(apart[:, 1].max()), 4) if len(apart) else None,
            most_it_could_remove_at_this_detection=round(float(best[1]) * PD, 4), median_removed=round(med * PD, 4))
    json.dump(res, open(os.path.join(O, "where_other.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
