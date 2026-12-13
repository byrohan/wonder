"""Evenly sampled surface wind reanalysis over the equatorial Pacific."""
import hashlib
import time
from pathlib import Path
from urllib.parse import urlencode
import numpy as np
from scipy.io import netcdf_file
from reanalysis import download,BASE,KTS

ROOT=Path('sources/summer')
MANIFEST=Path(__file__).with_name('summer.sha256')


def one(year,var):
    if var not in ('uwnd','vwnd'): raise ValueError(var)
    name=f'{var}.10m.{year}.nc'
    url=BASE+('10mSI/' if year<=1980 else '10mMO/')+name
    # May and most of September give context before and after June-August starts.
    args=dict(var=var,north=8,west=170,east=192,south=-6,horizStride=2,
              time_start=f'{year}-05-01T00:00:00Z',time_end=f'{year}-09-18T00:00:00Z',
              timeStride=1,accept='netcdf')
    path=ROOT/name
    if not path.is_file():
        time.sleep(6)
    download(url+'?'+urlencode(args),path)
    with netcdf_file(path,mmap=False) as f:
        t=f.variables['time']
        assert t.units.startswith(b'hours since 1800-1-1')
        times=t[:].astype('int64')
        assert np.all(np.diff(times)==3)
        start=np.datetime64('1800-01-01T00')+np.timedelta64(int(times[0]),'h')
        assert start==np.datetime64(f'{year}-05-01T00')
        lat,lon=[f.variables[k][:].astype('float64') for k in ('lat','lon')]
        a=f.variables[var]
        assert a.units==b'm/s' and a.dimensions[-2:]==('lat','lon')
        value=a[:].copy().reshape(len(times),len(lat),len(lon)).astype(float)
        assert np.max(abs(value))<200
        assert np.all(np.diff(lat)==2) and np.all(np.diff(lon)==2)
    digest=hashlib.sha256()
    for v in [times,lat,lon,value]:
        digest.update(np.ascontiguousarray(v,dtype='<f8').tobytes())
    key=digest.hexdigest()
    if MANIFEST.exists():
        table=dict(line.split()[::-1] for line in MANIFEST.read_text().splitlines())
        if name in table and key!=table[name]:raise ValueError('changed values: '+name)
    path.with_suffix('.digest').write_text(f'{key}  {name}\n')
    return start,lat,lon,value*KTS


def series(year):
    a,b=[one(year,k) for k in ('uwnd','vwnd')]
    assert all(np.array_equal(x,y) for x,y in zip(a[:3],b[:3]))
    return *a[:3],np.stack([a[-1],b[-1]],axis=-1)


if __name__=='__main__':
    for y in [1937,*range(2015,1978,-1)]:
        print(time.strftime('%H:%M:%S'),y,flush=True)
        ts,lat,lon,array=series(y)
        print(ts,array.shape,array.mean((0,1,2)).round(3),flush=True)
