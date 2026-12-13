#!/usr/bin/env python3
"""Winds along Earhart's Lae -> Howland route on 2 July 1937 from the NOAA 20th Century
Reanalysis v3 (ensemble mean + ensemble spread), compared with
  (a) the two Fleet Air Base forecasts the flight was planned on,
  (b) the wind Earhart radioed at 0718 GMT ("wind 23 knots"),
  (c) ICOADS ship reports (surface) from the same days.
Then: what true airspeed do the reported position/time pairs require under those winds?

Run fetch_20cr.py and fetch_icoads.py first.  Writes out/winds_along_route.csv,
out/ship_vs_20cr.csv, out/winds_summary.json and out/winds_route.png.
"""
import os, json
import numpy as np, pandas as pd, xarray as xr
from common import *

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data"); O = os.path.join(HERE, "out")
os.makedirs(O, exist_ok=True)

def load(name):
    da = xr.open_dataarray(os.path.join(D, f"20cr_{name}.nc"))
    if "level" in da.dims:
        da = da.sel(level=[l for l in da.level.values if 600 <= l <= 1000]).sortby("level")
        da = da.assign_coords(logp=("level", np.log(da.level.values))).swap_dims(level="logp")
    return da.sortby("lat").sortby("lon")

U, V, SU, SV = load("uwnd_mean"), load("vwnd_mean"), load("uwnd_spread"), load("vwnd_spread")
T0 = np.datetime64("1937-07-02T00:00")

def sample(da, hours, lats, lons, hpa):
    """Linear interpolation in time, log-pressure, lat, lon at paired points."""
    t = xr.DataArray(T0 + (np.asarray(hours) * 3600).astype("timedelta64[s]"), dims="p")
    kw = dict(time=t, lat=xr.DataArray(np.asarray(lats, float), dims="p"), lon=xr.DataArray(np.asarray(lons, float) % 360, dims="p"))
    if "logp" in da.dims: kw["logp"] = xr.DataArray(np.log(np.asarray(hpa, float)), dims="p")
    return da.interp(**kw).values

def along_route(wps, times, alt_ft, n=200):
    """wps: list of (lat,lon) waypoints; times: GMT hours at each waypoint; alt_ft: function(hour)->ft.
    Returns a frame of positions, winds and head/cross-wind components."""
    rows = []
    for (a, b, ta, tb) in zip(wps[:-1], wps[1:], times[:-1], times[1:]):
        f = (np.arange(n) + 0.5) / n
        la, lo = gc_interp(a, b, f); hrs = ta + f * (tb - ta)
        la2, lo2 = gc_interp(a, b, np.minimum(f + 0.5 / n, 1.0))
        trk = gc_bearing(la, lo, la2, lo2)
        hpa = ft_to_hpa(alt_ft(hrs))
        u, v = sample(U, hrs, la, lo, hpa) * MS_TO_KT, sample(V, hrs, la, lo, hpa) * MS_TO_KT
        su, sv = sample(SU, hrs, la, lo, hpa) * MS_TO_KT, sample(SV, hrs, la, lo, hpa) * MS_TO_KT
        tr = np.radians(trk)
        tail = u * np.sin(tr) + v * np.cos(tr)              # + = tailwind
        cross = u * np.cos(tr) - v * np.sin(tr)             # + = wind pushing aircraft to the RIGHT of track
        s_tail = np.hypot(su * np.sin(tr), sv * np.cos(tr)); s_cross = np.hypot(su * np.cos(tr), sv * np.sin(tr))
        wd, ws = wind_from(u, v)
        seg = gc_dist(*a, *b) / n
        rows.append(pd.DataFrame(dict(gmt=hrs, lat=la, lon=lo, track=trk, hpa=hpa, u=u, v=v, wdir=wd, wspd=ws,
                                      headwind=-tail, cross_right=cross, sd_head=s_tail, sd_cross=s_cross, seg_nm=seg)))
    return pd.concat(rows, ignore_index=True)

def alt_profile(hrs):
    """Pressure altitude flown (ft): radioed 7000 ft at 0418, 10000 ft at 0519, 8000 ft at 0718, 1000 ft at 1912.
    Between reports we hold the last reported level; descent assumed 1830-1912."""
    h = np.asarray(hrs, float)
    return np.interp(h, [0, 0.5, 4.3, 5.0, 6.5, 7.3, 18.5, 19.2, 30], [0, 7000, 7000, 10000, 10000, 8000, 8000, 1000, 1000])

def required_tas(df):
    """Mean true airspeed needed to cover each small segment at the uniform ground speed of its leg,
    allowing for the crab angle: TAS = sqrt((GS+head)^2 + cross^2)."""
    return np.sqrt((df.gs + df.headwind) ** 2 + df.cross_right ** 2)

def main():
    lae, how = PLACES["Lae"], PLACES["Howland"]
    out = {}
    scen = {"via 0718 fix (deg-min reading)": P0718_DM, "via 0718 fix (decimal reading)": P0718_DEC}
    frames = {}
    for name, p in scen.items():
        d1, d2 = gc_dist(*lae, *p), gc_dist(*p, *how)
        t = [0.0, 7.3, 19.2]
        df = along_route([lae, p, how], t, alt_profile)
        df["leg"] = np.where(df.gmt < 7.3, 1, 2)
        df["gs"] = np.where(df.leg == 1, d1 / 7.3, d2 / (19.2 - 7.3))
        df["tas_req"] = required_tas(df)
        frames[name] = df
        s = {}
        for leg, dist, dur in ((1, d1, 7.3), (2, d2, 11.9)):
            g = df[df.leg == leg]
            s[f"leg{leg}"] = dict(dist_nm=round(float(dist), 1), hours=dur, gs_kt=round(float(dist / dur), 1),
                                  headwind_kt=round(float(g.headwind.mean()), 1), headwind_sd_kt=round(float(g.sd_head.mean()), 1),
                                  cross_right_kt=round(float(g.cross_right.mean()), 1), cross_sd_kt=round(float(g.sd_cross.mean()), 1),
                                  tas_required_kt=round(float(g.tas_req.mean()), 1))
        out[name] = s
    df = frames["via 0718 fix (deg-min reading)"]
    df.round(3).to_csv(os.path.join(O, "winds_along_route.csv"), index=False)

    # hourly table for the README
    hourly = []
    for h in range(0, 20):
        g = df[(df.gmt >= h) & (df.gmt < h + 1)]
        if len(g) == 0: continue
        wd, ws = wind_from(g.u.mean(), g.v.mean())
        hourly.append(dict(gmt=f"{h:02d}-{h+1:02d}", lat=round(g.lat.mean(), 2), lon=round(g.lon.mean(), 2), alt_ft=int(alt_profile(h + 0.5)),
                           wind_from=int(round(wd)), wind_kt=round(float(ws), 1), headwind_kt=round(g.headwind.mean(), 1),
                           cross_right_kt=round(g.cross_right.mean(), 1), sd_kt=round(float(np.hypot(g.sd_head.mean(), g.sd_cross.mean())), 1)))
    hourly = pd.DataFrame(hourly); out["hourly"] = hourly.to_dict("records")
    print(hourly.to_string(index=False))

    # wind at the 0718 position and level vs "wind 23 knots"
    p = P0718_DM
    for lab, ft in (("8000ft", 8000), ("10000ft", 10000), ("1000ft", 1000)):
        u = sample(U, [7.3], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT; v = sample(V, [7.3], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT
        su = sample(SU, [7.3], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT; sv = sample(SV, [7.3], [p[0]], [p[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT
        wd, ws = wind_from(u, v)
        out[f"wind_at_0718_fix_{lab}"] = dict(from_deg=round(float(wd)), kt=round(float(ws), 1), spread_kt=round(float(np.hypot(su, sv)), 1))
    # wind over Howland through the morning, low level (search phase) and cruise level
    how_tab = []
    for h in (12, 15, 18, 19.2, 20.2, 21, 24):
        for ft in (1000, 8000):
            u = sample(U, [h], [how[0]], [how[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT; v = sample(V, [h], [how[0]], [how[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT
            su = sample(SU, [h], [how[0]], [how[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT; sv = sample(SV, [h], [how[0]], [how[1]], [ft_to_hpa(ft)])[0] * MS_TO_KT
            wd, ws = wind_from(u, v); how_tab.append(dict(gmt=h, alt_ft=ft, from_deg=int(round(wd)), kt=round(float(ws), 1), u_kt=round(float(u), 1), v_kt=round(float(v), 1), spread_kt=round(float(np.hypot(su, sv)), 1)))
    out["howland_winds"] = how_tab
    print(pd.DataFrame(how_tab).to_string(index=False))
    print(json.dumps({k: v for k, v in out.items() if k not in ("hourly", "howland_winds")}, indent=1))
    json.dump(out, open(os.path.join(O, "winds_summary.json"), "w"), indent=1)

    # figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(11, 8.5))
    lev = np.log(ft_to_hpa(8000)); t = np.datetime64("1937-07-02T09:00")
    uu = U.interp(time=t, logp=lev) * MS_TO_KT; vv = V.interp(time=t, logp=lev) * MS_TO_KT
    sp = np.hypot(uu, vv)
    c = ax[0].pcolormesh(uu.lon, uu.lat, sp, cmap="YlGnBu", vmin=0, vmax=30); plt.colorbar(c, ax=ax[0], label="kt")
    ax[0].quiver(uu.lon[::2], uu.lat[::2], uu.values[::2, ::2], vv.values[::2, ::2], scale=500, width=0.002)
    ax[0].plot(df.lon, df.lat, "r-", lw=1.5); 
    for k, (la, lo) in PLACES.items(): ax[0].plot(lo, la, "k^", ms=4); ax[0].annotate(k, (lo, la), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax[0].set_title("20CRv3 ensemble-mean wind at 8,000 ft pressure altitude, 09 GMT 2 July 1937, and the route via the 0718 GMT position")
    ax[0].set_xlabel("longitude (deg E)"); ax[0].set_ylabel("latitude")
    ax[1].plot(df.gmt, df.headwind, "b-", label="headwind component (20CRv3 mean)")
    ax[1].fill_between(df.gmt, df.headwind - df.sd_head, df.headwind + df.sd_head, color="b", alpha=0.2, label="ensemble spread (1 sd)")
    ax[1].plot(df.gmt, df.cross_right, "g-", label="crosswind pushing aircraft right of track (south)")
    ax[1].fill_between(df.gmt, df.cross_right - df.sd_cross, df.cross_right + df.sd_cross, color="g", alpha=0.2)
    ax[1].axhline(0, color="k", lw=0.5); ax[1].axvline(7.3, color="gray", ls=":")
    ax[1].set_xlabel("GMT hour, 2 July 1937"); ax[1].set_ylabel("knots"); ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
    plt.tight_layout(); plt.savefig(os.path.join(O, "winds_route.png"), dpi=110)

if __name__ == "__main__":
    main()
