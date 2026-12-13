#!/usr/bin/env python3
"""What two photographs of December 1938 show of the shore north of the Norwich City wreck.

1. A photograph from sea level (TIGHAR Research Bulletin 80, "1938NC.jpg") has men standing on the reef under
   the wreck's bow and the tree line of the shore behind. The men give the scale at the bow; the trees are
   farther off, so their height is at least (rows of tree line) x (metres per row at the bow).
2. An oblique aerial photograph of 1 December 1938 from HMS Leander's aircraft (Research Bulletin 68, published
   there cut into six strips) shows surf line, reef, beach and forest in one frame. Rows are turned into ground
   distance with d = K / (row - horizon row); K is set in each column by the reef being 260 m wide, and the
   horizon row is varied over a wide range because it cannot be seen.
It also prints the sea level hindcast for 1 December 1938 and the shadow across this beach on 9 July 1937,
measured square to the beach rather than due west. Photographs are fetched into data/photos1938/ (not in git).
Writes out/photos_1938.json"""
import os, json, urllib.request
from math import sin, cos, tan, asin, atan2, radians as R, degrees as Dg
import numpy as np, pandas as pd
from PIL import Image
from gardner_tide import predictor
from daylight import sun, LAT, LON

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data", "photos1938"); O = os.path.join(H, "out")
B80 = "https://tighar.org/Projects/Earhart/Archives/Research/Bulletins/80_LongFarewell/"; B68 = "https://tighar.org/Projects/Earhart/Archives/Research/Bulletins/68_LostandFound/images/"
MAN_ROWS = (13, 15, 17)        # height of the standing figures under the bow in 1938NC.jpg, in rows (read off a tenfold enlargement); a man is taken as 1.7 m
BEACH_FACES = 281.0            # bearing the beach faces beside the strip, from the satellite shoreline 100-460 m north of the wreck

def get(base, name):
    p = os.path.join(D, name)
    if not os.path.exists(p):
        os.makedirs(D, exist_ok=True); open(p, "wb").write(urllib.request.urlopen(urllib.request.Request(base + name, headers={"User-Agent": "research-script/1.0"}), timeout=60).read())
    return np.asarray(Image.open(p).convert("L")).astype(float)

def tree_line():
    a = get(B80, "1938NC.jpg"); out = {}
    for name, (x0, x1) in dict(right_of_bow=(620, 715), left_of_stern=(0, 100)).items():
        p = a[:, x0:x1].mean(1); beach = int(np.argmax(p[250:380])) + 250; sky = float(np.median(p[120:170])); dark = float(np.median(p[beach - 60:beach - 15]))
        crest = next(y for y in range(beach, 100, -1) if p[y] < (p[beach] + dark) / 2); top = next(y for y in range(crest - 8, 100, -1) if p[y] > (sky + dark) / 2)
        out[name] = dict(beach_row=beach, back_of_beach_row=crest, canopy_top_row=top, rows=crest - top, least_height_m=[round((crest - top) * 1.7 / m, 1) for m in MAN_ROWS[::-1]])
    return out

def aerial():
    a = np.vstack([get(B68, f"15_westend_0{i}.jpg")[:, :900] for i in range(1, 7)]); out = []
    for x in range(120, 330, 20):
        p = a[:, x - 6:x + 7].mean(1); surf = int(np.argmax(p[340:420])) + 340; hi = p[240:275].max(); rows = [y for y in range(240, 275) if p[y] > 0.8 * hi]; b0, b1 = rows[0], rows[-1]   # b0 back of sand, b1 water's edge
        f = next(y for y in range(b0, 180, -1) if p[y] < 0.45 * hi)                                                                                        # first dark vegetation going inland
        row = dict(column=x, surf_row=surf, sand_rows=[b0, b1], dark_from_row=f)
        for yh in (-80, -15, 60):
            K = 260.0 / (1 / (b1 - yh) - 1 / (surf - yh)); row[f"horizon_{yh}"] = dict(sand_m=round(K * (1 / (b0 - yh) - 1 / (b1 + 1 - yh))), sand_to_dark_m=round(K * (1 / (f - yh) - 1 / (b0 - yh))))
        out.append(row)
    return out

def main():
    f, _ = predictor("ocean"); g = pd.date_range("1938-12-01 18:00", "1938-12-02 04:30", freq="30min"); s = np.asarray(f(g)) / 1000.0
    tide = [dict(gmt=t.strftime("%d %H%M"), local_solar=(t + pd.Timedelta(hours=LON / 15)).strftime("%H%M"), sea_m=round(float(v), 2), water_on_strip_m=round(max(float(v) - 0.02, 0), 2)) for t, v in zip(g, s)]
    sh = []
    for hhmm in ("1913", "1930", "1945", "2000", "2015", "2030", "2048"):
        t = int(hhmm[:2]) + int(hhmm[2:]) / 60; dec, eot = sun(pd.Timestamp("1937-07-09").to_julian_date() + t / 24); Hh = R(15 * (t - (12 - LON / 15 - eot / 60)))
        el = asin(sin(R(LAT)) * sin(dec) + cos(R(LAT)) * cos(dec) * cos(Hh)); az = Dg(atan2(-sin(Hh), tan(dec) * cos(R(LAT)) - sin(R(LAT)) * cos(Hh))) % 360
        k = cos(R((az + 180) - BEACH_FACES)) / tan(el); sh.append(dict(gmt=hhmm, shadow_across_beach_per_m_of_height=round(k, 2), **{f"sand_shaded_m_trees_{h}m_set_back_{d}m": round(max(k * h - d, 0)) for h in (14, 18) for d in (10, 30, 50)}))
    a = aerial(); med = lambda key, yh: float(np.median([r[f"horizon_{yh}"][key] for r in a]))
    out = dict(tree_line_dec_1938=tree_line(), aerial_1_dec_1938=a, aerial_summary=dict(sand_width_m={str(yh): med("sand_m", yh) for yh in (-80, -15, 60)}, sand_to_dark_vegetation_m={str(yh): med("sand_to_dark_m", yh) for yh in (-80, -15, 60)}), sea_level_1_dec_1938=tide, shadow_9_july_1937=sh)
    print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(O, "photos_1938.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
