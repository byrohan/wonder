"""20CRv3 extension for long legs westward, southward or northward."""
from functools import lru_cache
from urllib.parse import urlencode
from pathlib import Path
from scipy.io import netcdf_file
import hashlib
import numpy as np
from reanalysis import download,BASE,ROOT,KTS
from sea import ROT
from airbase import Winds
SHAPE=(4,35,39,2)
CHECKS={'uwnd':'178228996414b119af7029904b2b0177e5c38572d692f46543b8c698c266eb29',
        'vwnd':'59c32a9847d52ceb243b0d0c1e3f8652a4a63db3e106ac958d7ac968468f56b7'}


def field(var):
    name=f'{var}.1937.nc'
    path=ROOT/'offshore'/name
    q=dict(var=var,north=18,west=164,east=202,south=-16,horizStride=1,
           time_start='1937-07-02T18:00:00Z',time_end='1937-07-03T03:00:00Z',
           timeStride=1,accept='netcdf')
    download(BASE+'prsSI/'+name+'?'+urlencode(q),path)
    with netcdf_file(path,mmap=False) as f:
        data=f.variables[var]
        assert data.units==b'm/s'
        tt=f.variables['time']
        assert tt.units.startswith(b'hours since 1800-1-1')
        t=tt[:].astype('int64')
        hours=(np.datetime64('1937-07-02T18')-np.datetime64('1800-01-01T00'))/np.timedelta64(1,'h')
        assert np.array_equal(t,hours+3*np.arange(4))
        assert np.array_equal(f.variables['lat'][:],np.arange(-16,19))
        assert np.array_equal(f.variables['lon'][:],np.arange(164,203))
        levels=f.variables['level'][:].astype(float)[::-1]
        keys=np.log(levels);a=np.log(1013.25)+5.2561*np.log1p(-6.87535e-6*1000.)
        k=int(np.searchsorted(keys,a))-1
        ratio=(a-keys[k])/(keys[k+1]-keys[k])
        pair=data[:].astype(float)[:,::-1][:,k:k+2]
        assert (abs(pair)<200).all()
        h=hashlib.sha256()
        for y in [levels[k:k+2],t,pair]:h.update(np.ascontiguousarray(y,dtype='<f8').tobytes())
        if var in CHECKS:assert h.hexdigest()==CHECKS[var]
        print('extended',var,h.hexdigest(),levels[k:k+2],flush=True)
        return (pair[:,0]*(1-ratio)+pair[:,1]*ratio)*KTS


@lru_cache(None)
def expanded():
    a=np.stack([field(var) for var in ['uwnd','vwnd']],axis=-1)
    assert a.shape==SHAPE
    met=Winds()
    for i in range(3):
        orig=met.grid(18+3*i,1000.)
        np.testing.assert_allclose(a[i,6:26,:27],orig[:,9:],atol=1.e-8)
    return np.ascontiguousarray(a@ROT.T)


if __name__=='__main__':print(expanded().shape)
