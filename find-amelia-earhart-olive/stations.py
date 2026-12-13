#!/usr/bin/env python3
"""The 1937 radio bearings against places where a transmitter is known to have stood.

Other agents have shown that the bearings do not fix a point (R1, R2, R6, R8, R9, R13) and that a submerged
reef fits as well as Gardner (R8). This is a different control: the bearings are set against the radio
stations that existed in the central Pacific in 1937, to see whether any of them lies on the same lines.
Bearings as the catalog gives them: Midway 175 (4 July 1512 GMT), Mokapu 213 (4 July 1523), Mokapu 215
(5 July 0630), Midway 201 (5 July 0638), Howland SSE or NNW by magnetic compass (5 July 1105), Wake 144
(5 July 1223). True geodesic bearings on WGS84. Magnetic variation at Howland in 1937 taken as 9.5 E, so SSE
or NNW magnetic is 167 or 347 true, within a 16-point sector of plus or minus 11.25.
Station coordinates are approximate (0.1 degree). Whether each station was sending on or near 3105 kHz at those
minutes is not established here. Writes out/stations.json"""
import os, json
import numpy as np
from pyproj import Geod

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out"); G = Geod(ellps="WGS84")
DF = {"Midway": (28.21, -177.37), "Mokapu": (21.45, -157.77), "Wake": (19.28, 166.65), "Howland": (0.807, -176.617)}
OBS = [("Midway", 175.0, "4 July 1512"), ("Mokapu", 213.0, "4 July 1523"), ("Mokapu", 215.0, "5 July 0630"), ("Midway", 201.0, "5 July 0638"), ("Howland", 167.0, "5 July 1105 (SSE or NNW magnetic)"), ("Wake", 144.0, "5 July 1223")]
PLACES = {"Gardner (Nikumaroro)": (-4.675, -174.518), "McKean": (-3.595, -174.123), "Howland (Itasca's base, colonists' set)": (0.807, -176.617), "Baker (colonists' set)": (0.194, -176.477), "Jarvis (colonists' set)": (-0.372, -159.997),
          "Tutuila, Samoa (US Navy radio)": (-14.28, -170.69), "Apia, Samoa (radio)": (-13.83, -171.77), "Suva, Fiji (radio)": (-18.14, 178.44), "Fanning (cable and radio station)": (3.86, -159.36), "Canton": (-2.81, -171.68),
          "Nauru (radio)": (-0.53, 166.92), "Ocean Island (radio)": (-0.87, 169.53), "Tarawa": (1.36, 172.93), "Jaluit (Japanese radio)": (5.92, 169.64), "Funafuti": (-8.52, 179.2), "Papeete, Tahiti (radio)": (-17.53, -149.57), "Rarotonga (radio)": (-21.23, -159.78)}

def off(a, b): return (a - b + 180) % 360 - 180

def main():
    rows = {}
    for name, (la, lo) in PLACES.items():
        r = {}
        for site, brg, when in OBS:
            if site.split()[0] == name.split()[0]: r[f"{site} {brg:.0f} ({when})"] = None; continue
            az, _, dist = G.inv(DF[site][1], DF[site][0], lo, la); az %= 360; d = off(az, brg)
            if site == "Howland": d = min(abs(d), abs(off(az, (brg + 180) % 360)))
            r[f"{site} {brg:.0f} ({when})"] = dict(true_bearing=round(float(az), 1), off_deg=round(float(abs(d)), 1), nm=round(dist / 1852))
        v = [x["off_deg"] for x in r.values() if x]; lim = [11.25 if k.startswith("Howland") else 5.0 for k, x in r.items() if x]; lim10 = [11.25 if k.startswith("Howland") else 10.0 for k, x in r.items() if x]
        rows[name] = dict(bearings=r, within_5_deg=int(sum(a <= b for a, b in zip(v, lim))), within_10_deg=int(sum(a <= b for a, b in zip(v, lim10))), of=len(v), rms_off_deg=round(float(np.sqrt(np.mean(np.square(v)))), 1), rms_without_midway_201=round(float(np.sqrt(np.mean(np.square([x["off_deg"] for k, x in r.items() if x and "201" not in k])))), 1))
    order = sorted(rows, key=lambda k: rows[k]["rms_without_midway_201"])
    for k in order:
        r = rows[k]; print(f"{k:42s} within5 {r['within_5_deg']}/{r['of']} within10 {r['within_10_deg']}/{r['of']} rms {r['rms_off_deg']:5.1f} (no 201: {r['rms_without_midway_201']:5.1f}) | " + " ".join(f"{(x['off_deg'] if x else float('nan')):5.1f}" for x in r["bearings"].values()))
    json.dump(dict(observations=[dict(site=s, bearing_true=b, when=w) for s, b, w in OBS], order_best_first=order, places=rows), open(os.path.join(O, "stations.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
