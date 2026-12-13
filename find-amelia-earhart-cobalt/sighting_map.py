#!/usr/bin/env python3
"""Map of the 1030 GMT sighting problem: the direct track from the Nukumanu position to Howland, a track
bent to pass 60 nm south of Nauru, USS Ontario on station, the steamer's logbook positions and its
dead-reckoned place at 1030 GMT, with 12 nm circles (how far ordinary lights carry). Writes out/sighting_map.png"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from common import *

O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
HOW = PLACES["Howland"]; NAURU = (-(32/60), 166 + 55/60); STEAMER = (-1.5154, 167.1427); AIM = (NAURU[0] - 1.0, NAURU[1])   # steamer from its own logged course 340 and 11 kt (R54)
f = np.linspace(0, 1, 200); fig, ax = plt.subplots(figsize=(11, 5.2))
la, lo = gc_interp(P0718_DM, HOW, f); ax.plot(lo % 360, la, "k-", lw=1.2, label="direct track, Nukumanu position to Howland")
la1, lo1 = gc_interp(P0718_DM, AIM, f); la2, lo2 = gc_interp(AIM, HOW, f)
ax.plot(np.r_[lo1, lo2] % 360, np.r_[la1, la2], "-", color="tab:red", lw=1.2, label="track aimed 60 nm south of Nauru (9 nm longer)")
d = pd.read_csv(os.path.join(O, "icoads_1937_box.csv"), dtype={"ID": str}); s = d[d.ID.fillna("").str.startswith("37914") & (d.MO == 7) & (d.DY <= 4)]
ax.plot(s.LON360, s.LAT, "o--", color="tab:blue", ms=4, lw=0.8, label="steamer 379140/379141 logbook positions, 1-4 July (ICOADS)")
for _, r in s.iterrows(): ax.annotate(f"{int(r.DY)} Jul {int(r.HR):02d}Z", (r.LON360, r.LAT), fontsize=6, xytext=(4, -2), textcoords="offset points", color="tab:blue")
th = np.linspace(0, 2 * np.pi, 100)
for nm, p, c in (("steamer at 1030 GMT (logged course 340, 11 kt)", STEAMER, "tab:blue"), ("USS Ontario at 1030 GMT (bridge log)", ONTARIO, "tab:green")):
    ax.plot(p[1], p[0], "*", color=c, ms=12, label=nm); ax.plot(p[1] + 12 / 60 * np.cos(th) / np.cos(np.radians(p[0])), p[0] + 12 / 60 * np.sin(th), color=c, lw=0.8)
ax.plot(NAURU[1], NAURU[0], "^", color="tab:orange", ms=9, label="Nauru (light and all-night working lights)"); ax.plot(AIM[1], AIM[0], "x", color="tab:red", ms=7)
ax.plot(P0718_DM[1], P0718_DM[0], "s", color="k", ms=6); ax.annotate("position radioed at 0718 GMT", P0718_DM[::-1], fontsize=7, xytext=(5, -10), textcoords="offset points")
ax.set_xlim(158, 172); ax.set_ylim(-5.2, 0.2); ax.set_aspect(1); ax.grid(lw=0.3); ax.set_xlabel("longitude E"); ax.set_ylabel("latitude")
ax.set_title("'A ship in sight ahead', 1030 GMT 2 July 1937: circles are 12 nm, about as far as ordinary ship's lights carry", fontsize=9); ax.legend(fontsize=7, loc="upper left")
plt.tight_layout(); plt.savefig(os.path.join(O, "sighting_map.png"), dpi=120)
