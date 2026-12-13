#!/usr/bin/env python3
"""Ground wave or sky wave?  What the Itasca's own strength log says about the two published radio ranges.

Two absolute readings of "strength 5" are in print and they are nearly opposite:

  Nauticos / Collins engineers   ground wave; strength 5 puts the aircraft within about 100 miles of Howland
  TIGHAR ("The 3105 Donut")      sky wave; at the last strength-5 call the aircraft was 80 to 210 nm away

Neither can be checked from the published material: one is under a non-disclosure agreement, the other
rests on an antenna model. But the two mechanisms differ in a way the log can test with no calibration.
Between 1744 and 2013 GMT the sun rose over the path (sunrise at Howland 1746 GMT). A ground wave over
sea does not care; it only grows as the aircraft closes. A sky wave at 3 MHz passes twice through the
D region, whose absorption grows quickly as the sun climbs. The Itasca logged strength 3 at 1744,
4 at 1815, and 5 at 1912, 1928 and 2013.

This script computes, for a range of distances, the change in field between those times for
  ground wave   NTIA LF/MF model over sea, from out/strength.json (R97)
  sky wave      inverse distance along the hop, less D-region absorption by the George-Bradley formula used in
                IONCAP and ITU-R Report 252:  L = 677.2 I sec(phi) / ((f + fH)^1.98 + 10.2) dB,
                I = (1 + 0.0037 R)(cos 0.881 chi)^1.3, chi the sun's zenith angle at mid-path.
Writes out/skywave_trend.json.
"""
import json
import os

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
HOWLAND = (0.8067, -176.6167)
F_MHZ, F_GYRO = 3.105, 0.92                      # gyro-frequency for about 0.33 gauss near the equator
TIMES = {"1744": 17.73, "1815": 18.25, "1912": 19.2, "1928": 19.47, "2013": 20.22}
LOGGED = {"1744": 3, "1815": 4, "1912": 5, "1928": 5, "2013": 5}
NM_KM = 1.852


def zenith(gmt_h, lat, lon):
    """Sun's zenith angle on 2 July (declination 23.0 deg, equation of time -3.9 min)."""
    dec = np.radians(23.0)
    ha = np.radians(15.0 * (gmt_h - 12.0 - 3.9 / 60.0) + lon)
    la = np.radians(lat)
    return np.degrees(np.arccos(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha)))


def sky(d_nm, gmt_h, r12=115.0, h_km=110.0):
    """Relative sky-wave field in dB for one hop of ground length d_nm reflected at h_km, the aircraft west of Howland."""
    d = d_nm * NM_KM
    path = 2.0 * np.hypot(d / 2.0, h_km)
    sec = np.hypot(d / 2.0, h_km) / h_km                       # secant of the ray's own angle from the vertical
    mid_lon = HOWLAND[1] - (d / 2.0) / (111.2 * np.cos(np.radians(HOWLAND[0])))
    chi = zenith(gmt_h, HOWLAND[0], mid_lon)
    i = (1 + 0.0037 * r12) * np.clip(np.cos(np.radians(0.881 * chi)), 0, None) ** 1.3
    loss = 677.2 * i * sec / ((F_MHZ + F_GYRO) ** 1.98 + 10.2)
    return -20 * np.log10(path) - loss, float(loss), float(chi)


def main():
    t = json.load(open(os.path.join(O, "strength.json")))["ground_wave_3105kHz_sea"]
    gd, ge = np.array(t["nm"], float), np.array(t["dB_uV_per_m_10W"], float)
    ground = lambda d: float(np.interp(np.clip(d, gd[0], gd[-1]), gd, ge))
    out = dict(logged_strength=LOGGED, sunrise_check_zenith_at_howland={k: round(float(zenith(v, *HOWLAND)), 1) for k, v in TIMES.items()},
               absorption_dB_overhead={}, cases=[])
    for k, v in TIMES.items():
        out["absorption_dB_overhead"][k] = {str(r): round(sky(1.0, v, r)[1], 1) for r in (80, 115, 150)}
    print("sun's zenith angle at Howland:", out["sunrise_check_zenith_at_howland"])
    print("D-region loss straight up, dB (R12 = 80 / 115 / 150):", out["absorption_dB_overhead"])
    # the aircraft was, by its own words, about 200 miles out at 1744 and 100 at 1815; try a spread of both
    worst = dict(sky=-1e9, ground=1e9)
    print("\n d1744 d1815  d(S5) |  ground wave: 1815-1744, S5-1815 | sky wave E layer: 1815-1744, 1912-1815, 2013-1815 | F layer: 2013-1815")
    for d44, d15 in ((200, 100), (230, 130), (170, 90), (260, 160)):
        for d5 in (10, 20, 40, 60, 87, 100, 150, 210):
            g1, g2 = ground(d15) - ground(d44), ground(d5) - ground(d15)
            row = dict(nm_at_1744=d44, nm_at_1815=d15, nm_at_strength_5=d5, ground_1815_minus_1744_dB=round(g1, 1), ground_S5_minus_1815_dB=round(g2, 1), sky={})
            for r in (80, 115, 150):
                for h, name in ((110.0, "E"), (300.0, "F")):
                    s44, s15 = sky(d44, TIMES["1744"], r, h)[0], sky(d15, TIMES["1815"], r, h)[0]
                    s12, s13 = sky(d5, TIMES["1912"], r, h)[0], sky(d5, TIMES["2013"], r, h)[0]
                    row["sky"]["%s layer, R12 %d" % (name, r)] = dict(d1815_minus_1744=round(float(s15 - s44), 1), d1912_minus_1815=round(float(s12 - s15), 1),
                                                                    d2013_minus_1815=round(float(s13 - s15), 1), d2013_minus_1912=round(float(s13 - s12), 1))
                    worst["sky"] = max(worst["sky"], float(s13 - s15))
                # the E layer cannot turn 3 MHz back near sunrise but can two hours later: F2 hop early, E hop at 2013
                x = float(sky(d5, TIMES["2013"], r, 110.0)[0] - sky(d15, TIMES["1815"], r, 300.0)[0])
                row["sky"]["F early then E, R12 %d" % r] = dict(d2013_minus_1815=round(x, 1))
                worst["sky"] = max(worst["sky"], x)
            out["cases"].append(row)
            if (d44, d15) == (200, 100):
                e, f = row["sky"]["E layer, R12 115"], row["sky"]["F layer, R12 115"]
                print("%5d %5d %6d |  %+6.1f %+6.1f | %+6.1f %+6.1f %+6.1f | %+6.1f" % (d44, d15, d5, g1, g2, e["d1815_minus_1744"], e["d1912_minus_1815"], e["d2013_minus_1815"], f["d2013_minus_1815"]))
    out["sky_wave_2013_minus_1815_dB_best_case_over_all_rows"] = round(worst["sky"], 1)
    same = [v["d2013_minus_1912"] for c in out["cases"] for v in c["sky"].values() if "d2013_minus_1912" in v]
    out["sky_wave_2013_minus_1912_dB_range"] = [round(min(same), 1), round(max(same), 1)]
    far = [v["d2013_minus_1815"] for c in out["cases"] if c["nm_at_strength_5"] >= 87 for v in c["sky"].values()]
    out["sky_wave_2013_minus_1815_dB_at_87_to_210_nm"] = [round(min(far), 1), round(max(far), 1)]
    print("sky wave, 2013 minus 1815, aircraft 87 to 210 nm away at 2013:", out["sky_wave_2013_minus_1815_dB_at_87_to_210_nm"])
    out["ground_wave_S5_minus_1815_dB_when_closer"] = [round(min(c["ground_S5_minus_1815_dB"] for c in out["cases"] if c["nm_at_strength_5"] < c["nm_at_1815"]), 1),
                                                       round(max(c["ground_S5_minus_1815_dB"] for c in out["cases"]), 1)]
    print("\nsky wave, 2013 minus 1815: the most favourable of %d combinations is %+.1f dB (logged: strength 4 -> 5)" % (len(out["cases"]) * 9, worst["sky"]))
    print("sky wave, 2013 minus 1912 at the same distance (logged: 5 and 5):", out["sky_wave_2013_minus_1912_dB_range"])
    print("ground wave, strength-5 position minus the 1815 position, when closer:", out["ground_wave_S5_minus_1815_dB_when_closer"])
    json.dump(out, open(os.path.join(O, "skywave_trend.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
