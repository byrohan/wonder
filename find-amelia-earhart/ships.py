#!/usr/bin/env python3
"""Ship weather reports (ICOADS R3.1) around Earhart's route, 30 Jun - 5 Jul 1937:
  1. check the 20CRv3 10 m winds against every ship wind report in the box (independent validation -
     note 20CRv3 assimilates only surface PRESSURE, never the ship winds);
  2. reconstruct the track of the UK-logbook ship (ICOADS ID 379140/379141) that was steaming to Nauru
     and compute where she was at 1030 GMT 2 July, when Earhart radioed "ship in sight ahead";
  3. list the reports that fall close to the aircraft's track in space and time.
Run fetch_icoads.py and fetch_20cr.py first. Writes out/ship_vs_20cr.csv, out/ships_summary.json, out/ships_map.png
"""
import os, json
import numpy as np, pandas as pd, xarray as xr
from common import *

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data"); O = os.path.join(HERE, "out")
T0 = np.datetime64("1937-07-02T00:00")

def main():
    d = pd.read_csv(os.path.join(O, "icoads_1937_box.csv"), dtype={"ID": str, "SUPP": str, "C1": str})
    d["time"] = pd.to_datetime(dict(year=d.YR, month=d.MO, day=d.DY)) + pd.to_timedelta(d.HR.fillna(0), unit="h")
    d["gmt_h"] = (d.time - pd.Timestamp("1937-07-02")).dt.total_seconds() / 3600.0   # hours relative to 00Z 2 July
    out = {}

    # ---------- 1. validation of 20CRv3 10 m wind against ship winds
    u10 = xr.open_dataarray(os.path.join(D, "20cr_u10_mean.nc")); v10 = xr.open_dataarray(os.path.join(D, "20cr_v10_mean.nc"))
    s = d[(d.time >= "1937-06-30") & (d.time <= "1937-07-05") & d.LAT.between(-16, 12) & d.LON360.between(140, 190)
          & d.D.notna() & d.W.notna() & (d.D <= 360)].copy()
    s = s[~((s.AT < 15) | (s.SST < 15))]          # drop obviously mis-located reports (cold air/sea at the equator)
    kw = dict(time=xr.DataArray(s.time.values, dims="p"), lat=xr.DataArray(s.LAT.values, dims="p"), lon=xr.DataArray(s.LON360.values, dims="p"))
    s["u20"] = u10.interp(**kw).values; s["v20"] = v10.interp(**kw).values
    th = np.radians(s.D); s["u_ship"] = -s.W * np.sin(th); s["v_ship"] = -s.W * np.cos(th)
    s["spd20"] = np.hypot(s.u20, s.v20); s["dir20"] = wind_from(s.u20, s.v20)[0]
    s["ddir"] = (s.dir20 - s.D + 180) % 360 - 180
    m = s[s.W > 1.5]     # direction is meaningless in near-calms
    out["validation"] = dict(
        n=int(len(s)), u_bias_ms=round(float((s.u20 - s.u_ship).mean()), 2), v_bias_ms=round(float((s.v20 - s.v_ship).mean()), 2),
        u_rmse_ms=round(float(np.sqrt(((s.u20 - s.u_ship) ** 2).mean())), 2), v_rmse_ms=round(float(np.sqrt(((s.v20 - s.v_ship) ** 2).mean())), 2),
        u_corr=round(float(np.corrcoef(s.u20, s.u_ship)[0, 1]), 2), v_corr=round(float(np.corrcoef(s.v20, s.v_ship)[0, 1]), 2),
        speed_ship_mean_ms=round(float(s.W.mean()), 2), speed_20cr_mean_ms=round(float(s.spd20.mean()), 2),
        dir_diff_median_deg=round(float(m.ddir.median()), 1), dir_absdiff_median_deg=round(float(m.ddir.abs().median()), 1), n_dir=int(len(m)))
    s[["time", "LAT", "LON360", "ID", "DCK", "D", "W", "u_ship", "v_ship", "u20", "v20", "dir20", "spd20", "ddir", "N"]].round(2).to_csv(os.path.join(O, "ship_vs_20cr.csv"), index=False)

    # ---------- 2. the ship steaming to Nauru (UK Met Office logbook deck 216, ID 379140 then 379141)
    k = d[d.ID.isin(["379140", "379141"])].sort_values("time")
    trk = [dict(time=str(r.time)[:16], lat=r.LAT, lon=r.LON360, wind_from=r.D, wind_ms=r.W, cloud_oktas=r.N, slp=r.SLP) for r in k.itertuples()]
    a = k[k.time == "1937-07-01 18:00"].iloc[0]; b = k[k.time == "1937-07-02 00:00"].iloc[0]; c = k[k.time == "1937-07-03 18:00"].iloc[0]
    # positions in the supplemental (original) record are to the arc-minute: parse them rather than the 0.1 deg core
    def dm(sup):
        i = sup.index("S16"); lat = -(int(sup[i-4:i-2]) + int(sup[i-2:i]) / 60); lon = int(sup[i+1:i+4]) + int(sup[i+4:i+6]) / 60
        return lat, lon
    pa, pb, pc = dm(a.SUPP), dm(b.SUPP), dm(c.SUPP)
    spd = gc_dist(*pa, *pb) / 6.0; crs = gc_bearing(*pa, *pb)
    nauru = PLACES["Nauru"]
    d_nauru = gc_dist(*pb, *nauru); brg_nauru = gc_bearing(*pb, *nauru)
    eta_h = d_nauru / spd                                   # hours after 00Z 2 Jul
    back_h = gc_dist(*nauru, *pc) / (gc_dist(*pc, *dm(k[k.time == "1937-07-04 00:00"].iloc[0].SUPP)) / 6.0)
    pos1030 = gc_dest(pb[0], pb[1], brg_nauru, spd * 10.5)
    lae, how = PLACES["Lae"], PLACES["Howland"]
    def xtrack(p, a_, b_):   # signed cross-track distance (nm), + = right of track a_->b_
        d13 = gc_dist(*a_, *p) / R_NM; th13 = np.radians(gc_bearing(*a_, *p)); th12 = np.radians(gc_bearing(*a_, *b_))
        return float(np.degrees(np.arcsin(np.sin(d13) * np.sin(th13 - th12))) * 60)
    out["nauru_ship"] = dict(
        icoads_id="379140 (to 2 Jul) / 379141 (from 3 Jul), deck 216 = UK Met Office marine logbooks",
        pos_0000_2jul=dict(lat=round(pb[0], 3), lon=round(pb[1], 3)), speed_kt=round(float(spd), 1), course_deg=round(float(crs)),
        dist_to_nauru_nm_at_00Z=round(float(d_nauru)), eta_nauru_gmt_h_2jul=round(float(eta_h), 1),
        implied_departure_nauru_gmt_h=round(float(42 - back_h), 1),
        pos_1030_2jul=dict(lat=round(float(pos1030[0]), 2), lon=round(float(pos1030[1]), 2)),
        dist_from_nauru_at_1030_nm=round(float(gc_dist(*pos1030, *nauru))), bearing_from_nauru_deg=round(float(gc_bearing(*nauru, *pos1030))),
        offset_from_direct_Lae_Howland_track_nm=round(-xtrack(pos1030, lae, how)),  # + = north (left) of track
        offset_from_0718fix_Howland_track_nm=round(-xtrack(pos1030, P0718_DM, how)),
        dist_from_Ontario_station_nm=round(float(gc_dist(*pos1030, *ONTARIO))),
        along_track_from_0718fix_nm=round(float(gc_dist(*P0718_DM, *pos1030))), track=trk)
    # ground speed Earhart would need from the 0718 fix to be abeam each ship at 1030 GMT
    out["gs_needed_0718_to_1030"] = dict(to_nauru_ship_kt=round(float(gc_dist(*P0718_DM, *pos1030) / 3.2), 1),
                                         to_ontario_station_kt=round(float(gc_dist(*P0718_DM, *ONTARIO) / 3.2), 1))

    # ---------- 3. reports near the aircraft in space and time (track via 0718 fix, uniform speeds)
    near = []
    for r in d[(d.gmt_h >= -6) & (d.gmt_h <= 26)].itertuples():
        h = min(max(r.gmt_h, 0), 19.2)
        p = gc_interp(lae, P0718_DM, h / 7.3) if h <= 7.3 else gc_interp(P0718_DM, how, (h - 7.3) / 11.9)
        dist = float(gc_dist(r.LAT, r.LON360, float(p[0]), float(p[1])))
        if dist < 400 and not (r.SST is not None and r.SST < 15):
            near.append(dict(time=str(r.time)[:16], lat=r.LAT, lon=r.LON360, id=r.ID, deck=r.DCK, wind_from=r.D, wind_kt=None if pd.isna(r.W) else round(r.W * MS_TO_KT, 1),
                             cloud_oktas=r.N, slp=r.SLP, nm_from_aircraft_then=round(dist)))
    out["reports_within_400nm_of_aircraft"] = near
    json.dump(out, open(os.path.join(O, "ships_summary.json"), "w"), indent=1, default=str)
    print(json.dumps({k_: v for k_, v in out.items() if k_ != "reports_within_400nm_of_aircraft"}, indent=1, default=str)[:3500])
    print(pd.DataFrame(near).to_string(index=False))

    # ---------- map
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(13, 6.5))
    w = d[(d.gmt_h >= -24) & (d.gmt_h <= 30) & d.D.notna() & (d.D <= 360) & ~(d.SST < 15)]
    th = np.radians(w.D); ax.quiver(w.LON360, w.LAT, -w.W * np.sin(th), -w.W * np.cos(th), w.gmt_h, cmap="coolwarm", scale=220, width=0.0025)
    f = np.linspace(0, 1, 50); la, lo = gc_interp(lae, P0718_DM, f); ax.plot(lo, la, "k-", lw=1.2); la, lo = gc_interp(P0718_DM, how, f); ax.plot(lo, la, "k-", lw=1.2, label="route via 0718 GMT position")
    ax.plot(k.LON360, k.LAT, "m.-", lw=1, label="UK logbook ship 379140/1 (to Nauru and back)")
    ax.plot(pos1030[1], pos1030[0], "m*", ms=14, label="that ship at 1030 GMT 2 Jul (dead reckoned)")
    ax.plot(ONTARIO[1], ONTARIO[0], "bs", ms=7, label="USS Ontario guard station (approx.)")
    for kname, (la_, lo_) in PLACES.items(): ax.plot(lo_, la_, "k^", ms=4); ax.annotate(kname, (lo_, la_), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlim(140, 192); ax.set_ylim(-16, 12); ax.grid(alpha=0.3); ax.legend(fontsize=8, loc="upper left")
    ax.set_title("ICOADS ship wind reports, 1 Jul 00Z - 3 Jul 06Z 1937 (arrows: direction wind blows toward; colour: hours from 00Z 2 Jul)")
    ax.set_xlabel("longitude (deg E)"); ax.set_ylabel("latitude"); plt.tight_layout(); plt.savefig(os.path.join(O, "ships_map.png"), dpi=110)

if __name__ == "__main__":
    main()
