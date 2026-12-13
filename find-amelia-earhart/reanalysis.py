"""Small NetCDF subsets from NOAA PSL, NOAA-CIRES-DOE 20CRv3.

Only the requested dates and grid box are transferred. Keep the files off Git.
"""
import argparse
from pathlib import Path
import hashlib
import os
import time
import subprocess
from urllib.parse import urlencode

import numpy as np
from scipy.io import netcdf_file

ROOT=Path(os.environ.get("WIND_ROOT","sources/weather"))
BASE="https://psl.noaa.gov/thredds/ncss/grid/Datasets/20thC_ReanV3/"
DOWNLOAD_AFTER=0.
KTS=3600/1852


def download(url,path):
    global DOWNLOAD_AFTER
    if path.exists():
        return
    path.parent.mkdir(exist_ok=True,parents=True)
    time.sleep(max(0.,DOWNLOAD_AFTER-time.monotonic()))
    temp=path.with_suffix(".part")
    subprocess.run(["curl","-fsSL","--proto","=https","--proto-redir","=https",
                    "--retry","3","--retry-delay","10","--max-time","180",
                    "--max-filesize","16000000","-o",str(temp),url],check=True)
    with netcdf_file(temp,mmap=False) as f:
        assert "time" in f.variables
    temp.replace(path)
    DOWNLOAD_AFTER=time.monotonic()+3.


# Request just the dates used. The first seven yearly subsets were already
# retrieved for the full season. Later boxes shrink to reduce server work.
SMALL={
   2000:("08-02","08-26"),2003:("07-30","09-03"),2004:("06-30","07-18"),
   2005:("08-02","08-16"),2006:("07-23","09-07"),2007:("08-27","09-06"),
   2009:("06-29","07-07"),2010:("06-18","07-27"),2012:("05-31","06-08"),
   2014:("07-28","09-07"),2015:("07-31","09-07"),
}


def field(var,year=1937,pressure=False,spread=False):
    assert var in ("uwnd","vwnd")
    folder=("prs" if pressure else "10m")+("SI" if year<=1980 else "MO")
    name=var+("." if pressure else ".10m.")+f"{year}.nc"
    base=BASE+("spreads/" if spread else "")+folder+"/"+name
    north,west,east,south=(9,155,190,-10) if pressure else (9,173,189,-4)
    if pressure:
        assert year==1937
        t1,t2="07-02","07-03"
    elif year==1937:
        t1,t2="07-01","07-20"
    else:
        t1,t2=SMALL.get(year,("05-30","09-19"))
    params=dict(var=var,north=north,west=west,east=east,south=south,horizStride=1,
                time_start=f"{year}-{t1}T00:00:00Z",time_end=f"{year}-{t2}T00:00:00Z",
                timeStride=1,accept="netcdf")
    path=ROOT/("spread" if spread else "mean")/(("subset-" if year in SMALL else "")+name)
    download(base+"?"+urlencode(params),path)
    with netcdf_file(path,mmap=False) as f:
        v=f.variables[var]
        assert v.units==b"m/s" and v.dimensions[-2:]==("lat","lon")
        t=f.variables["time"]
        assert t.units.startswith(b"hours since 1800-1-1")
        tt=t[:].astype("int64")
        assert np.all(np.diff(tt)==3)
        start=np.datetime64("1800-01-01T00")+np.timedelta64(int(tt[0]),"h")
        assert start==np.datetime64(f"{year}-{t1}T00")
        lat=f.variables["lat"][:].astype(float)
        lon=f.variables["lon"][:].astype(float)
        values=v[:].astype(np.float64)
        if pressure:
            levels=f.variables["level"][:].astype(float)
            keep=(levels>=600)&(levels<=1000)
            values=values[:,keep]
            levels=levels[keep]
            assert np.all(np.diff(levels)<0)
        assert np.max(abs(values))<200
        assert np.all(np.diff(lat)==1) and np.all(np.diff(lon)==1)
        # Hash actual arrays rather than time-dependent server attribution headers.
        arrays=[tt,lat,lon]+([levels] if pressure else [])+[values]
        d=hashlib.sha256()
        for a in arrays:
            d.update(np.ascontiguousarray(a,dtype="<f8").tobytes())
        key=path.relative_to(ROOT).as_posix()
        digest=d.hexdigest()
        check=Path(__file__).with_name("winds.sha256")
        if check.is_file():
            table=dict(line.split()[::-1] for line in check.read_text().splitlines())
            if key in table and table[key]!=digest:
                raise ValueError(f"{key} has changed")
        path.with_suffix(".digest").write_text(f"{digest}  {key}\n")
        return start,lat,lon,levels if pressure else None,values*KTS


def load(year=1937,pressure=False,spread=False):
    a=field("uwnd",year,pressure,spread)
    b=field("vwnd",year,pressure,spread)
    assert all(np.array_equal(x,y) for x,y in zip(a[:4],b[:4]))
    return *a[:4], np.stack([a[-1],b[-1]],axis=-1)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--modern",action="store_true")
    cfg=p.parse_args()
    for pressure in [True,False]:
        for spread in [False,True]:
            group=load(1937,pressure,spread)
            print("pressure" if pressure else "surface","spread" if spread else "mean",
                  group[0],group[-1].shape,flush=True)
    if cfg.modern:
        # Years represented by suitable drogued JJA starts inside 90 NM,
        # stopping at the end of 20CRv3. These dates depend on the fixed GDP snapshot.
        for y in [1991,1992,1993,1995,1997,1998,1999,2000,2003,
                  2004,2005,2006,2007,2009,2010,2012,2014,2015]:
            group=load(y)
            print(group[0],group[-1].shape,flush=True)
