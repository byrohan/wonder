#!/usr/bin/env python3
"""Could a flight to Gardner, calling on 6210 kHz as announced, have gone unheard by the Itasca?

At 2013 GMT the aircraft said it would repeat its message on 6210 kHz. The Itasca logged a watch on
6210 from 2014 and heard nothing (silence.py). An aircraft that went down within the hour explains that.
The Gardner hypothesis has it flying on for about three more hours, 350 nm to the south-south-east.
The usual answer for the silence is that the ship lay inside the "skip zone" of 6210.

A skip zone exists only where the ionosphere cannot turn the wave back at a steep angle: where the
critical frequency times the secant of the angle of incidence is below 6.21 MHz. This script asks the
standard climatological ionosphere (PyIRI, CCIR coefficients, 2 July, mid-1937 solar activity) what the
critical frequencies were over the path, and then compares the sky-wave signal the Itasca would have had
from a Gardner-bound aircraft with the signal Lae had the afternoon before, when Lae did hear the same
transmitter on 6210 at 0418, 0519 and 0718 GMT.

Sky wave: one hop by the E layer or the F2 layer, whichever is supported and stronger (an F2 ray must be
steep enough to pass through the E layer); inverse distance along the hop; D-region absorption by the
George-Bradley formula at the ray's own angle. Flat-earth geometry, good to about 800 nm.
Writes out/gardner_6210.json.
"""
import json
import os

import numpy as np
import PyIRI
import PyIRI.main_library as ml

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
HOWLAND = (0.8067, -176.6167)
GARDNER = (-4.675, -174.52)
LAE = (-6.733, 147.0)
FIX_0718 = (-4.55, 159.7)                 # the aircraft's 0718 GMT position report, 736 nm from Lae
F_GYRO = 0.92
R12 = 110.0                               # mid-1937 smoothed sunspot number on the scale the formulas use
F107 = 63.7 + 0.728 * R12 + 0.00089 * R12 ** 2
NM = 1.852
SLOTS = ((20.75, 0.4), (21.25, 0.8), (21.75, 0.4), (22.25, 0.8), (22.75, 0.4), (23.25, 0.8))
LISTEN = {20.75: 0.9, 21.25: 0.9, 21.75: 0.5, 22.25: 0.9, 22.75: 0.9, 23.25: 0.9}   # 2145 falls in a 35-minute gap in the watch


def zenith(gmt_h, lat, lon):
    dec = np.radians(23.0)
    ha = np.radians(15.0 * (gmt_h - 12.0 - 3.9 / 60.0) + lon)
    la = np.radians(lat)
    return float(np.degrees(np.arccos(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha))))


def iono(gmt_h, lat, lon, f107=F107):
    for year in (1937, 1957):
        try:
            F2, F1, E, Es, sun, mag, edp = ml.IRI_density_1day(year, 7, 2, np.array([gmt_h]), np.array([lon]), np.array([lat]),
                                                             np.arange(90, 600, 10.0), f107, PyIRI.coeff_dir, 0)
            return float(F2["fo"][0, 0]), float(F2["hm"][0, 0]), float(E["fo"][0, 0]), year
        except Exception:
            continue
    raise RuntimeError("PyIRI would not run")


def between(a, b, frac):
    return a[0] + (b[0] - a[0]) * frac, a[1] + ((b[1] - a[1] + 180) % 360 - 180) * frac


def dist_nm(a, b):
    la1, lo1, la2, lo2 = map(np.radians, (a[0], a[1], b[0], b[1]))
    return float(np.degrees(np.arccos(np.clip(np.sin(la1) * np.sin(la2) + np.cos(la1) * np.cos(la2) * np.cos(lo2 - lo1), -1, 1))) * 60)


def hop(f_mhz, gmt_h, tx, rx, f107=F107, r12=R12):
    """One-hop sky wave from tx to rx: mode, whether it is supported, loss and relative field (dB)."""
    d = dist_nm(tx, rx) * NM
    mid = between(tx, rx, 0.5)
    fo2, hm2, foe, year = iono(gmt_h, mid[0], mid[1], f107)
    sec = lambda h: float(np.hypot(d / 2.0, h) / h)          # secant of the ray's angle from the vertical, flat earth
    chi = zenith(gmt_h, mid[0], mid[1])
    i = (1 + 0.0037 * r12) * max(np.cos(np.radians(0.881 * chi)), 0.0) ** 1.3
    modes = {}
    if foe * sec(110.0) >= f_mhz:                             # turned back by the E layer
        modes["E"] = 110.0
    if fo2 * sec(hm2) >= f_mhz and foe * sec(hm2) < f_mhz:    # turned back by F2, and steep enough to pass through E
        modes["F2"] = hm2
    best = None
    for name, h in modes.items():
        loss = 677.2 * i * sec(h) / ((f_mhz + F_GYRO) ** 1.98 + 10.2)
        field = -20 * np.log10(2.0 * np.hypot(d / 2.0, h)) - loss
        if best is None or field > best[2]:
            best = (name, loss, field)
    return dict(nm=round(d / NM), foF2=round(fo2, 1), hmF2=round(hm2), foE=round(foe, 1), mode=best[0] if best else "none",
                supported=best is not None, sun_zenith=round(chi), absorption_dB=round(float(best[1]), 1) if best else None,
                field_rel_dB=round(float(best[2]), 1) if best else -999.0, iono_year=year)


def main():
    out = dict(f107=round(F107), r12=R12, lae=[], gardner=[], skip=[])
    print("Lae, the afternoon before (the same transmitter on 6210 was heard):")
    for gmt, frac in ((4.3, 4.3 / 7.3), (5.32, 5.32 / 7.3), (7.3, 1.0)):
        r = hop(6.21, gmt, between(LAE, FIX_0718, frac), LAE)
        r["gmt"] = gmt
        out["lae"].append(r)
        print("  %5.2f GMT %4d nm  foF2 %4.1f  mode %-2s  supported %s  absorption %5.1f dB  field %6.1f" % (gmt, r["nm"], r["foF2"], r["mode"], r["supported"], r["absorption_dB"], r["field_rel_dB"]))
    ref = [r["field_rel_dB"] for r in out["lae"]]
    print("\nItasca, from an aircraft leaving the line at 2013 GMT for Gardner (course 157, 115 to 130 kt over the ground):")
    L = dist_nm(HOWLAND, GARDNER)
    surv = 1.0
    for t, p in SLOTS:
        rows = []
        for start in (-40.0, 0.0, 40.0):                  # nm from Howland toward Gardner at 2013
            for gs in (115.0, 130.0):
                along = start + gs * (t - 20.22)
                if along > L:
                    continue
                pos = between(HOWLAND, GARDNER, along / L)
                if dist_nm(pos, HOWLAND) < 5:
                    continue
                a, b = hop(6.21, t, pos, HOWLAND), hop(3.105, t, pos, HOWLAND)
                rows.append(dict(start=start, gs=gs, **a, field_3105_rel_dB=b["field_rel_dB"], absorption_3105_dB=b["absorption_dB"]))
        if not rows:
            continue
        f6 = [r["field_rel_dB"] for r in rows]
        f3 = [r["field_3105_rel_dB"] for r in rows]
        sup = all(r["supported"] for r in rows)
        d = [r["nm"] for r in rows]
        surv *= 1 - p * LISTEN[t]
        rec = dict(gmt=t, nm=[min(d), max(d)], foF2=[min(r["foF2"] for r in rows), max(r["foF2"] for r in rows)], all_supported=sup,
                   field_6210_rel_dB=[min(f6), max(f6)], against_weakest_Lae_dB=[round(min(f6) - min(ref), 1), round(max(f6) - min(ref), 1)],
                   against_strongest_Lae_dB=[round(min(f6) - max(ref), 1), round(max(f6) - max(ref), 1)],
                   field_3105_rel_dB=[min(f3), max(f3)], chance_of_silence_so_far=round(surv, 4), cases=rows)
        out["gardner"].append(rec)
        print("  %5.2f GMT %3d-%3d nm  foF2 %4.1f-%4.1f  6210 turned back: %s | 6210 field against Lae's weakest %+5.1f to %+5.1f dB, strongest %+5.1f to %+5.1f | 3105 is %5.1f to %5.1f dB below 6210 | silence so far %.3f" % (
            t, min(d), max(d), rec["foF2"][0], rec["foF2"][1], sup, *rec["against_weakest_Lae_dB"], *rec["against_strongest_Lae_dB"],
            min(a_ - b_ for a_, b_ in zip(f6, f3)), max(a_ - b_ for a_, b_ in zip(f6, f3)), surv))
    print("\nIs there a skip zone on 6210?  Lowest critical frequency over the path, by solar activity:")
    for f107 in (70.0, 110.0, F107):
        lo = min(iono(t, *between(HOWLAND, GARDNER, fr), f107)[0] for t in (20.25, 20.75, 21.25, 22.25, 23.25) for fr in (0.0, 0.25, 0.5))
        out["skip"].append(dict(f107=round(f107), lowest_foF2_MHz=round(lo, 1), skip_zone=bool(lo < 6.21)))
        print("  F10.7 %3d: lowest foF2 %.1f MHz -> %s" % (f107, lo, "skip zone possible" if lo < 6.21 else "no skip zone at any distance"))
    out["chance_of_silence_if_calling_on_6210_to_gardner"] = round(surv, 4)
    alt = 1.0
    for t, p in SLOTS:
        if t > 20.75:                                      # the 2045 slot is inside ground-wave range anyway
            alt *= 1 - (0.78 if p == 0.8 else 0.25) * LISTEN[t]
    first = 1.0
    for t, p in SLOTS:
        if t > 20.75:
            first *= 1 - p * LISTEN[t]
    out["from_2115_only"] = dict(rates_from_1745=round(first, 4), rates_from_the_whole_night=round(alt, 4))
    print("\nunheard on 6210 from 2115 to 2315: %.3f with the call rates from 1745, %.3f with those from the whole night" % (first, alt))
    json.dump(out, open(os.path.join(O, "gardner_6210.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
