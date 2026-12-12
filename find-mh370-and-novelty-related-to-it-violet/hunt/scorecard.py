"""Score every proposed end point against the hard data, with one model for all of them.

For each proposal (survey/theories.md) this computes
  * how far it is from the 7th ping ring (00:19:29 UTC, BTO 18,400 us) and what that means in timing sigmas,
  * whether the aircraft could have reached it by fuel exhaustion (distance from the last radar fix),
  * for points on the ring: how the fitted-route distribution of posterior.py rates that latitude,
  * the final descent rate implied by the last two frequency readings, as a check on "glide" theories.
Output: results/scorecard.json and a printed table.
"""
import json
import math
from pathlib import Path

import numpy as np

import paths
import sat

HERE = Path(__file__).resolve().parent
T7 = sat.hms("00:19:29.416")
LAST_RADAR = (6.578, 96.342, sat.hms("18:22:12"))
EXHAUST = sat.hms("00:17:30")

# name, lat, lon, basis, searched?
PROPOSALS = [
    ("DSTG/ATSB hotspot 2015", -38.0, 88.0, "satellite pings, unpiloted", "yes (ATSB)"),
    ("CSIRO drift 2017", -35.6, 92.8, "drift + satellite objects", "yes (OI 2018)"),
    ("UGIB 2020", -34.2342, 93.7875, "pings + fuel + drift", "yes (ATSB, OI)"),
    ("Iannello high-priority gap", -34.53, 93.84, "sonar gap near UGIB", "yes (OI 2025)"),
    ("Blelly-Marchand ditching", -35.6, 93.1, "piloted glide", "partly"),
    ("UWA drift (Pattiaratchi)", -32.5, 96.5, "drift", "near-arc yes"),
    ("Nesterov drift", -29.0, 98.9, "drift", "near-arc yes"),
    ("Ulich 2026 (blog)", -38.7, 86.9, "route refit", "yes (ATSB)"),
    ("Hardy 2015", -39.379, 87.106, "geometry, ditching", "edge"),
    ("Godfrey WSPR 2021", -33.177, 95.300, "WSPR", "largely"),
    ("Godfrey WSPR 2023", -29.128, 99.934, "WSPR", "no"),
    ("Lyne 'Penang longitude hole'", -33.02, 100.27, "simulator track x Penang longitude", "no"),
    ("Kadri E1 2017", -23.662, 96.676, "hydroacoustic", "no"),
    ("Anderson 'Java anomaly'", -8.36, 107.92, "seismo-acoustic event 01:15 UTC", "no"),
    ("Kristensen 2018 (Christmas Is.)", -13.279, 106.964, "own ping solution + contrail", "no"),
    ("Ocean Shield pings 2014", -21.0, 104.0, "33 kHz detections", "yes (Bluefin)"),
    ("Haixun 01 pings 2014", -25.975, 101.461, "37.5 kHz pulses", "not confirmed"),
    ("Zaharie simulator end point", -45.1, 104.1, "home simulator file", "no"),
    ("Curtin event, official fix", 2.11, 69.31, "sound at HA01/Rottnest 01:34 UTC", "no"),
    ("Curtin line at Chagos-Laccadive Ridge", -2.3, 73.7, "same sound, other range", "no"),
    ("Kudahuvadhoo sighting (Maldives)", 2.67, 72.89, "eyewitnesses 01:15 UTC", "no"),
    ("Chagos Trench east of the Bank", -7.0, 73.5, "user suggestion / Maldives line", "no"),
    ("Diego Garcia", -7.31, 72.41, "speculation", "n/a"),
    ("Bay of Bengal (GeoResonance)", 20.0, 90.5, "'multispectral' claim", "no"),
    ("Baikonur (northern route)", 46.05, 63.25, "spoofed-data theory", "n/a"),
    ("Cambodia jungle", 12.089, 104.151, "Google Maps image", "no"),
]


def gc_km(lat1, lon1, lat2, lon2):
    a, b, d = np.radians(lat1), np.radians(lat2), np.radians(np.asarray(lon2) - lon1)
    x = np.sin(a) * np.sin(b) + np.cos(a) * np.cos(b) * np.cos(d)
    return np.degrees(np.arccos(np.clip(x, -1, 1))) * 111.195


def main():
    arc_lat = np.arange(-48.0, 56.0, 0.05)
    arc_lon = paths.arc_lon_v(T7, 18400.0, arc_lat, 0.0)
    post = json.loads((HERE / "results" / "posterior.json").read_text())["cases"]["+ fuel (all)"]
    edges, w = np.array(post["edges"]), np.array(post["weights"])
    rows = []
    print(f"{'proposal':<38}{'km off 7th arc':>15}{'timing sigma':>13}{'nearest arc lat':>16}{'route-fit weight':>17}{'speed needed kt':>16}")
    for name, la, lo, basis, searched in PROPOSALS:
        d = gc_km(la, lo, arc_lat, arc_lon)
        i = int(np.argmin(d))
        resid = float(paths.bto_v(T7, np.array([la]), np.array([lo]), 0.0)[0] - 18400.0)
        sig = resid / paths.SIG_BTO_LOGON
        j = int(np.floor((arc_lat[i] - edges[0]) / (edges[1] - edges[0])))
        rel = float(w[j] / w.max()) if 0 <= j < len(w) else 0.0
        v = float(gc_km(LAST_RADAR[0], LAST_RADAR[1], la, lo) / 1.852 / ((EXHAUST - LAST_RADAR[2]) / 3600.0))
        rows.append({"name": name, "lat": la, "lon": lo, "basis": basis, "searched": searched, "km_off_arc": float(d[i]),
                     "bto_residual_us": resid, "bto_sigma": sig, "nearest_arc_lat": float(arc_lat[i]),
                     "route_fit_weight_rel_to_peak": rel if d[i] < 150 else None, "min_avg_speed_kt": v})
        print(f"{name:<38}{d[i]:>15.0f}{sig:>13.0f}{arc_lat[i]:>16.2f}{(f'{rel:.2f}' if d[i] < 150 else '-'):>17}{v:>16.0f}")
    # final descent implied by the last two frequency readings, for a representative best route
    top = json.loads((HERE / "results" / "posterior.json").read_text())["top_routes"][0]
    la, lo, trk, gs = top["end_lat"], top["end_lon"], top["end_trk"], top["end_gs"]
    desc = {}
    for label, tm, obs in (("00:19:29", "00:19:29.416", 182.0), ("00:19:37", "00:19:37.443", -2.0)):
        t = sat.hms(tm)
        f0 = sat.bfo(t, la, lo, 10.7, gs, trk, 0.0, bias=150.2)
        f1 = sat.bfo(t, la, lo, 10.7, gs, trk, -1000.0, bias=150.2)
        roc = (obs - f0) / (f1 - f0) * -1000.0
        desc[label] = {"bfo_level_flight": f0, "bfo_observed": obs, "implied_descent_fpm": -roc}
        print(f"final descent at {label}: level flight would give {f0:.0f} Hz, observed {obs:.0f} Hz -> descent {-roc:,.0f} ft/min")
    (HERE / "results" / "scorecard.json").write_text(json.dumps({"proposals": rows, "final_descent": desc}, indent=1))


if __name__ == "__main__":
    main()
