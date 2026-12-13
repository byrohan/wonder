#!/usr/bin/env python3
"""Wider scan of ICOADS R3.1 for June-July 1937 (run fetch_icoads.py first):
  A. the whole voyage of the Nauru-bound ship (ID 379140/379141) - where did she come from and go to?
  B. every marine report within 450 nm of Howland or of Gardner (Nikumaroro), 2-31 July 1937:
     who was logging weather there, when is the first report after the loss, how close did anyone pass?
  C. the US Navy aerological reports (deck 281) made during the carrier search.
Writes out/ships_wide.json and out/ships_near_howland_gardner.csv"""
import os, gzip, json
import numpy as np, pandas as pd
from fetch_icoads import parse, DATA, OUT, FILES
from common import gc_dist, PLACES

def main():
    rows = []
    for fn in FILES:
        with gzip.open(os.path.join(DATA, fn), "rt", encoding="latin-1") as f:
            for line in f:
                try: lat = int(line[12:17]) / 100; lon = int(line[17:23]) / 100
                except ValueError: continue
                if lon < 0: lon += 360
                if (-14 <= lat <= 16 and 158 <= lon <= 200) or line[34:43].strip() in ("379140", "379141"):
                    r = parse(line); r["LON360"] = lon; rows.append(r)
    d = pd.DataFrame(rows).sort_values(["MO", "DY", "HR"])
    d["when"] = ["1937-%02d-%02d %02d:%02dZ" % (m, dy, int(h), int(round((h % 1) * 60))) for m, dy, h in zip(d.MO, d.DY, d.HR.fillna(0))]
    how, gar, nauru, akl = PLACES["Howland"], PLACES["Gardner (Nikumaroro)"], PLACES["Nauru"], (-36.84, 174.77)
    d["nm_howland"] = gc_dist(d.LAT.values, d.LON360.values, *how).round(); d["nm_gardner"] = gc_dist(d.LAT.values, d.LON360.values, *gar).round()
    out = {}
    # A
    k = d[d.ID.isin(["379140", "379141"])]
    first, last = k.iloc[0], k.iloc[-1]
    legs = k[["LAT", "LON360"]].values; hrs = ((k.MO.values - 6) * 30 + k.DY.values) * 24 + k.HR.values
    sp = [float(gc_dist(*legs[i], *legs[i + 1]) / (hrs[i + 1] - hrs[i])) for i in range(len(k) - 1) if 0 < hrs[i + 1] - hrs[i] <= 18]
    out["nauru_ship_voyage"] = dict(
        n_reports=int(len(k)), first=dict(when=first.when, lat=first.LAT, lon=first.LON360, nm_from_auckland=round(float(gc_dist(first.LAT, first.LON360, *akl)))),
        last=dict(when=last.when, lat=last.LAT, lon=last.LON360), speed_kt_median=round(float(np.median(sp)), 1), speed_kt_min_max=[round(min(sp), 1), round(max(sp), 1)],
        hours_back_to_auckland_latitude_at_first_report=round(float(gc_dist(first.LAT, first.LON360, *akl) / np.median(sp)), 1),
        track=[dict(when=r.when, lat=r.LAT, lon=r.LON360, id=r.ID) for r in k.itertuples()])
    # B
    july = d[(d.MO == 7) & (d.DY >= 2) & ~(d.SST < 15)]
    near = july[(july.nm_howland < 450) | (july.nm_gardner < 450)]
    near[["when", "LAT", "LON360", "ID", "DCK", "D", "W", "N", "VV", "WW", "SLP", "nm_howland", "nm_gardner"]].to_csv(os.path.join(OUT, "ships_near_howland_gardner.csv"), index=False)
    def closest(col):
        r = july.loc[july[col].idxmin()]; return dict(when=r.when, lat=r.LAT, lon=r.LON360, id=str(r.ID), deck=int(r.DCK), nm=float(r[col]))
    wk1 = july[(july.DY <= 9)]
    out["near"] = dict(n_within_450nm=int(len(near)),
                       first_week_2_to_9_july=dict(n_within_300nm_howland=int((wk1.nm_howland < 300).sum()), n_within_300nm_gardner=int((wk1.nm_gardner < 300).sum()),
                                                  closest_to_howland=dict(when=wk1.loc[wk1.nm_howland.idxmin()].when, nm=float(wk1.nm_howland.min()), id=str(wk1.loc[wk1.nm_howland.idxmin()].ID)),
                                                  closest_to_gardner=dict(when=wk1.loc[wk1.nm_gardner.idxmin()].when, nm=float(wk1.nm_gardner.min()), id=str(wk1.loc[wk1.nm_gardner.idxmin()].ID))),
                       closest_to_howland_all_july=closest("nm_howland"), closest_to_gardner_all_july=closest("nm_gardner"),
                       by_ship=[dict(id=str(i), deck=int(dk), n=int(len(g)), first=g.when.iloc[0], last=g.when.iloc[-1], min_nm_howland=float(g.nm_howland.min()), min_nm_gardner=float(g.nm_gardner.min()))
                                for (i, dk), g in near.fillna({"ID": ""}).groupby(["ID", "DCK"])])
    # C
    n = d[(d.DCK == 281) & (d.MO == 7)]
    out["navy_aerological_deck281"] = [dict(when=r.when, lat=r.LAT, lon=r.LON360, wind_from=r.D, wind_kt=round(r.W * 1.943844, 1), slp=r.SLP, vis_code=r.VV, nm_howland=r.nm_howland) for r in n.itertuples()]
    json.dump(out, open(os.path.join(OUT, "ships_wide.json"), "w"), indent=1, default=str)
    o = dict(out); v = dict(o["nauru_ship_voyage"]); v.pop("track"); print(json.dumps(v, indent=1, default=str)); print(json.dumps(o["near"], indent=1, default=str)[:2600])
    print("navy deck 281 reports:", len(n), "| nearest to Howland:", min(x["nm_howland"] for x in out["navy_aerological_deck281"]), "nm")

if __name__ == "__main__":
    main()
