#!/usr/bin/env python3
"""Fetch a small space/time subset of the NOAA-CIRES-DOE 20th Century Reanalysis v3
(ensemble mean and ensemble spread) for the Earhart flight from NOAA PSL, using plain
OPeNDAP index subsetting over HTTPS (a tiny built-in DODS decoder; no netCDF-DAP needed).

Region 16S-12N, 140E-170W; 1937-06-30 00Z .. 1937-07-05 00Z (3-hourly);
levels 1000-600 hPa.  Output: data/20cr_<name>.nc (about 2 MB each).

Source: https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html
"""
import os, re, sys, time, struct
import numpy as np, requests, xarray as xr

BASE = "https://psl.noaa.gov/thredds/dodsC/Datasets/20thC_ReanV3"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT, exist_ok=True)
T0, T1 = np.datetime64("1937-06-30T00"), np.datetime64("1937-07-05T00")
LAT, LON, PLEV = (-16.0, 12.0), (140.0, 190.0), (600.0, 1000.0)

JOBS = [  # (output name, dataset path, variable)
    ("uwnd_mean", "prsSI/uwnd.1937.nc", "uwnd"), ("vwnd_mean", "prsSI/vwnd.1937.nc", "vwnd"),
    ("uwnd_spread", "spreads/prsSI/uwnd.1937.nc", "uwnd"), ("vwnd_spread", "spreads/prsSI/vwnd.1937.nc", "vwnd"),
    ("u10_mean", "10mSI/uwnd.10m.1937.nc", "uwnd"), ("v10_mean", "10mSI/vwnd.10m.1937.nc", "vwnd"),
    ("u10_spread", "spreads/10mSI/uwnd.10m.1937.nc", "uwnd"), ("v10_spread", "spreads/10mSI/vwnd.10m.1937.nc", "vwnd"),
    ("hgt_mean", "prsSI/hgt.1937.nc", "hgt"),
]
S = requests.Session()

def get(url):
    for attempt in range(5):
        try:
            r = S.get(url, timeout=180)
            if r.status_code == 200: return r.content
            print("  http", r.status_code, r.text[:200])
        except Exception as e:
            print("  retry", repr(e)[:150])
        time.sleep(4 * (attempt + 1))
    sys.exit("failed: " + url)

def dods(url_base, expr):
    """Return {name: ndarray} for a DODS request of one array / grid."""
    raw = get(f"{url_base}.dods?{expr}")
    head, _, body = raw.partition(b"\nData:\n")
    decl = re.findall(r"(Float32|Float64|Int32|Int16)\s+(\w+)((?:\[[^\]]+\])+);", head.decode())
    out, pos, seen = {}, 0, set()
    for typ, name, dims in decl:
        key = name if name not in seen else name + "_map"
        seen.add(name)
        n = struct.unpack(">i", body[pos:pos+4])[0]; pos += 8
        dt = {"Float32": ">f4", "Float64": ">f8", "Int32": ">i4", "Int16": ">i4"}[typ]
        size = n * np.dtype(dt).itemsize
        arr = np.frombuffer(body[pos:pos+size], dtype=dt).astype(dt[1:]); pos += size
        shape = [int(x) for x in re.findall(r"=\s*(\d+)\]", dims)]
        out[key] = arr.reshape(shape) if len(shape) > 1 else arr
    return out

def idx(coord, lo, hi):
    i = np.where((coord >= lo) & (coord <= hi))[0]
    return int(i.min()), int(i.max())

def fetch(name, path, var):
    out = os.path.join(OUT, f"20cr_{name}.nc")
    if os.path.exists(out) and os.path.getsize(out) > 10000:
        print("have", out); return
    url = f"{BASE}/{path}"
    dds = get(url + ".dds").decode()
    haslev = "level" in dds
    c = dods(url, "time,lat,lon" + (",level" if haslev else ""))
    t = np.datetime64("1800-01-01T00") + c["time"].astype("timedelta64[h]")
    t0, t1 = idx(t, T0, T1); y0, y1 = idx(c["lat"], *LAT); x0, x1 = idx(c["lon"], *LON)
    expr = f"{var}[{t0}:{t1}]"
    if haslev:
        z0, z1 = idx(c["level"], *PLEV); expr += f"[{z0}:{z1}]"
    expr += f"[{y0}:{y1}][{x0}:{x1}]"
    g = dods(url, expr)
    coords = {"time": t[t0:t1+1].astype("datetime64[ns]")}
    dims = ["time"]
    if haslev: coords["level"] = c["level"][z0:z1+1]; dims.append("level")
    coords["lat"] = c["lat"][y0:y1+1]; coords["lon"] = c["lon"][x0:x1+1]; dims += ["lat", "lon"]
    da = xr.DataArray(g[var], coords=coords, dims=dims, name=var)
    da.to_netcdf(out)
    print("wrote", out, dict(da.sizes), "range", float(da.min()), float(da.max()))

if __name__ == "__main__":
    for job in JOBS:
        fetch(*job); time.sleep(1)
