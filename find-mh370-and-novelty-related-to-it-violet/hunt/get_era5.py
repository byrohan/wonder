"""Download the ERA5 reanalysis fields used by the route simulations and the contrail analysis.

Source: the public ARCO-ERA5 copy on Google Cloud (no account needed),
gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3
Output: data/era5/era5_pl.nc (about 250 MB; data/ is not committed).
"""
import os
import sys
import time
from pathlib import Path

import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "era5"
STORE = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
VARS = ["u_component_of_wind", "v_component_of_wind", "temperature", "specific_humidity", "geopotential",
        "specific_cloud_ice_water_content", "fraction_of_cloud_cover"]
LEVELS = [100, 125, 150, 175, 200, 225, 250, 300, 350, 400, 450, 500, 600, 700, 850, 1000]
T0, T1 = "2014-03-07T16:00", "2014-03-08T08:00"
LAT, LON = slice(15, -45), slice(75, 115)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ds = xr.open_zarr(STORE, storage_options={"token": "anon"}, chunks=None)
    times = ds.time.sel(time=slice(T0, T1)).values
    for v in VARS:
        f = OUT / f"{v}.nc"
        if f.exists():
            print("have", v, flush=True)
            continue
        parts = []
        for t in times:
            t0 = time.time()
            for attempt in range(4):
                try:
                    a = ds[v].sel(time=t).sel(level=LEVELS, latitude=LAT, longitude=LON).load()
                    break
                except Exception as e:  # network hiccup: wait and retry
                    print("retry", v, str(t)[:16], type(e).__name__, flush=True)
                    time.sleep(10 * (attempt + 1))
            else:
                raise SystemExit(f"could not read {v} {t}")
            parts.append(a.astype("float32"))
            print(v, str(t)[:16], f"{time.time()-t0:.1f}s", flush=True)
        xr.concat(parts, dim="time").to_dataset(name=v).to_netcdf(f)
    xr.merge([xr.open_dataset(OUT / f"{v}.nc") for v in VARS]).to_netcdf(OUT / "era5_pl.nc")
    print("done", flush=True)


if __name__ == "__main__":
    main()
