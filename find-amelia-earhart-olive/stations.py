#!/usr/bin/env python3
"""The 1937 radio bearings against places where a transmitter is known to have stood.

Other agents have shown that the bearings do not fix a point (R1, R2, R6, R8, R9, R13) and that a submerged
reef fits as well as Gardner (R8). This is a different control: the bearings are set against the radio
stations that existed in the central Pacific in 1937, and against the cutter Itasca where she was at the
minute of each bearing (her track is read by bearings_itasca.py), to see what else lies on the same lines.
The five bearings TIGHAR's catalog counts: Mokapu 213 (4 July 1523 GMT; "plus or minus 10" by its operator),
Mokapu 215 (5 July 0630; 213 in another report), Midway 201 (5 July 0638), Howland SSE or NNW by magnetic
compass (5 July 1105), Wake 144 (5 July 1223).
CORRECTION, 13 December 2026. Until then this script also carried "Midway 175 (4 July 1512)" as a sixth
bearing. No such bearing was taken: the Midway memo says the signal was "far too weak to take a QTE" there and
that Honolulu "reported taking a QTE on it which might be 175 approximately" (Jacobson RADREST record 1740).
So that 175 is Mokapu's, where it points 39 degrees from Gardner. Midway did read 175 the next night (1103 GMT
5 July) on a strong steady carrier that lasted over two hours, which its operator discarded as a foreign
station (record 1753). Both are listed after the five and kept out of the main score. A first correction
also added "Mokapu 215 at 1225 GMT 5 July" from a note in the catalog; the Honolulu memo's 1225 entry only
refers back to the two earlier Mokapu bearings, so that was dropped too.
True geodesic bearings on WGS84. Magnetic variation at Howland in 1937 taken as 9.5 E, so SSE
or NNW magnetic is 167 or 347 true, within a 16-point sector of plus or minus 11.25.
Station coordinates are approximate (0.1 degree). Whether each station was sending on or near 3105 kHz at those
minutes is not established here. Writes out/stations.json"""
import os, json
import numpy as np
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); G = Geod(ellps="WGS84")
DF = {"Midway": (28.21, -177.37), "Mokapu": (21.45, -157.77), "Wake": (19.28, 166.65), "Howland": (0.807, -176.617)}
OBS = [("Mokapu", 213.0, "4 July 1523"), ("Mokapu", 215.0, "5 July 0630"), ("Midway", 201.0, "5 July 0638"), ("Howland", 167.0, "5 July 1105 (SSE or NNW magnetic)"), ("Wake", 144.0, "5 July 1223"),
       ("Mokapu", 175.0, "4 July 1512, relayed by Midway, doubtful"), ("Midway", 175.0, "5 July 1103, two-hour carrier, doubtful")]
WHEN = ["1937-07-04 15:26", "1937-07-05 06:30", "1937-07-05 06:38", "1937-07-05 11:05", "1937-07-05 12:23", "1937-07-04 15:12", "1937-07-05 11:03"]   # GMT of each bearing, for the Itasca's position
PLACES = {"Gardner (Nikumaroro)": (-4.675, -174.518), "McKean": (-3.595, -174.123), "Howland (Itasca's base, colonists' set)": (0.807, -176.617), "Baker (colonists' set)": (0.194, -176.477), "Jarvis (colonists' set)": (-0.372, -159.997),
          "Tutuila, Samoa (US Navy radio)": (-14.28, -170.69), "Apia, Samoa (radio)": (-13.83, -171.77), "Suva, Fiji (radio)": (-18.14, 178.44), "Fanning (cable and radio station)": (3.86, -159.36), "Canton": (-2.81, -171.68),
          "Nauru (radio)": (-0.53, 166.92), "Ocean Island (radio)": (-0.87, 169.53), "Tarawa": (1.36, 172.93), "Jaluit (Japanese radio)": (5.92, 169.64), "Funafuti": (-8.52, 179.2), "Papeete, Tahiti (radio)": (-17.53, -149.57), "Rarotonga (radio)": (-21.23, -159.78)}

def off(a, b): return (a - b + 180) % 360 - 180

def main():
    from bearings_itasca import track, at
    f = track(); ship = [at(f, w) for w in WHEN]
    rows = {}
    for name, pos in list(PLACES.items()) + [("Itasca (where she was at each bearing's minute)", None)]:
        r = {}
        for i, (site, brg, when) in enumerate(OBS):
            la, lo = pos if pos else ship[i]
            if site.split()[0] == name.split()[0]: r[f"{site} {brg:.0f} ({when})"] = None; continue
            az, _, dist = G.inv(DF[site][1], DF[site][0], lo, la); az %= 360; d = off(az, brg)
            if site == "Howland": d = min(abs(d), abs(off(az, (brg + 180) % 360)))
            r[f"{site} {brg:.0f} ({when})"] = dict(true_bearing=round(float(az), 1), off_deg=round(float(abs(d)), 1), nm=round(dist / 1852))
        main = {k: x for k, x in r.items() if x and "doubtful" not in k}; v = [x["off_deg"] for x in main.values()]; lim = [11.25 if k.startswith("Howland") else 5.0 for k in main]; lim10 = [11.25 if k.startswith("Howland") else 10.0 for k in main]
        rms = lambda keep: round(float(np.sqrt(np.mean(np.square([x["off_deg"] for k, x in r.items() if x and keep(k)])))), 1)
        one = {}                                                                                   # one line per station: Mokapu's three bearings count once
        for k, x in main.items(): one.setdefault(k.split()[0], []).append(x["off_deg"])
        rows[name] = dict(bearings=r, within_5_deg=int(sum(a <= b for a, b in zip(v, lim))), within_10_deg=int(sum(a <= b for a, b in zip(v, lim10))), of=len(v), rms_off_deg=rms(lambda k: "doubtful" not in k), rms_without_midway_201=rms(lambda k: "doubtful" not in k and "201" not in k),
                          rms_one_line_per_station=round(float(np.sqrt(np.mean([np.mean(np.square(q)) for q in one.values()]))), 1), rms_with_the_two_175s=rms(lambda k: True))
    order = sorted(rows, key=lambda k: rows[k]["rms_off_deg"])
    for k in order:
        r = rows[k]; print(f"{k:42s} within5 {r['within_5_deg']}/{r['of']} within10 {r['within_10_deg']}/{r['of']} rms {r['rms_off_deg']:5.1f} (no 201: {r['rms_without_midway_201']:5.1f}; per station {r['rms_one_line_per_station']:5.1f}; with the 175s {r['rms_with_the_two_175s']:5.1f}) | " + " ".join(f"{(x['off_deg'] if x else float('nan')):5.1f}" for x in r["bearings"].values()))
    json.dump(dict(order_by_one_line_per_station=sorted(rows, key=lambda k: rows[k]["rms_one_line_per_station"]), order_without_midway_201=sorted(rows, key=lambda k: rows[k]["rms_without_midway_201"]), order_with_the_two_175s=sorted(rows, key=lambda k: rows[k]["rms_with_the_two_175s"]), observations=[dict(site=s, bearing_true=b, when=w) for s, b, w in OBS], order_best_first=order, places=rows), open(os.path.join(O, "stations.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
