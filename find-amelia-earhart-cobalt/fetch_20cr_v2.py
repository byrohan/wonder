#!/usr/bin/env python3
"""Cross-check data: the OLDER 20th Century Reanalysis version 2 (2-degree, 6-hourly, different model,
observation set and sea-surface temperatures) for the same days and region. Output data/20crv2_<var>.nc"""
import os, re, time, numpy as np, xarray as xr
from fetch_20cr import get, dods, idx, OUT, T0, T1, LAT, LON, PLEV

BASE = "https://psl.noaa.gov/thredds/dodsC/Datasets/20thC_ReanV2/pressure"

def fetch(var):
    out = os.path.join(OUT, f"20crv2_{var}.nc")
    if os.path.exists(out) and os.path.getsize(out) > 5000: print("have", out); return
    url = f"{BASE}/{var}.1937.nc"
    das = get(url + ".das").decode()
    units = re.search(r'time \{.*?String units "hours since ([0-9\-]+)', das, flags=re.S).group(1)
    y, m, d_ = [int(x) for x in units.split("-")]
    c = dods(url, "time,lat,lon,level")
    if y < 1678:   # "hours since 1-1-1": convert through the known first step of the file (1937-01-01 00Z)
        t = np.datetime64("1937-01-01T00") + (c["time"] - c["time"][0]).astype("timedelta64[h]")
    else:
        t = np.datetime64(f"{y:04d}-{m:02d}-{d_:02d}T00") + c["time"].astype("timedelta64[h]")
    t0, t1 = idx(t, T0, T1); y0, y1 = idx(c["lat"], *LAT); x0, x1 = idx(c["lon"], *LON); z0, z1 = idx(c["level"], *PLEV)
    g = dods(url, f"{var}[{t0}:{t1}][{z0}:{z1}][{y0}:{y1}][{x0}:{x1}]")
    da = xr.DataArray(g[var], dims=["time", "level", "lat", "lon"], name=var,
                      coords=dict(time=t[t0:t1+1].astype("datetime64[ns]"), level=c["level"][z0:z1+1], lat=c["lat"][y0:y1+1], lon=c["lon"][x0:x1+1]))
    da.to_netcdf(out); print("wrote", out, dict(da.sizes), float(da.min()), float(da.max()))

if __name__ == "__main__":
    for v in ("uwnd", "vwnd"): fetch(v); time.sleep(1)
