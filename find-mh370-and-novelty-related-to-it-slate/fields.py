"""Extract only the needed space-time subset using each store's native chunking."""
from itertools import product
from pathlib import Path
import json

import numpy as np
from numcodecs import Blosc
from netCDF4 import Dataset, num2date

from acquire import D, R, OCEAN, fetch, zget, sha

dates = np.arange('2014-03-07','2014-04-04',dtype='datetime64[D]')


def ocean(model, dates=dates, depths=(0,15), output=None, bounds=(-37.25,-14.5,68,111)):
    meta = json.loads(zget(model,'.zmetadata'))['metadata']
    def read(name,*idx):
        spec = meta[name+'/.zarray']
        assert spec['compressor']['id']=='blosc' and spec['order']=='C' and not spec['filters']
        b = zget(model,name+'/' + '.'.join(map(str,idx)))
        return np.frombuffer(Blosc().decode(b),dtype=spec['dtype']).reshape(spec['chunks'])

    def axis(name):
        m = meta[name+'/.zarray']
        return read(name,0)[:m['shape'][0]]
    x, y, z, t = map(axis, ['longitude','latitude','elevation','time'])
    assert '1950-01-01' in meta['time/.zattrs']['units']
    t = np.datetime64('1950-01-01T00') + t.astype('timedelta64[h]')
    groups = [np.searchsorted(t.astype('datetime64[D]'),dates),
              np.abs(z[None,:]+np.asarray(depths)[:,None]).argmin(1),
              np.where((y>=bounds[0])&(y<=bounds[1]))[0],
              np.where((x>=bounds[2])&(x<=bounds[3]))[0]]
    assert np.array_equal(t[groups[0]].astype('datetime64[D]'),dates)
    out = np.empty(tuple(map(len,groups))+(2,),dtype=np.int16)
    print(model, out.shape, z[groups[1]], t[groups[0][0]], x[groups[3][0]], y[groups[2][0]],flush=True)
    chunks = np.array(meta['uo/.zarray']['chunks'])
    blocks = list(product(*(np.unique(g//n) for g,n in zip(groups,chunks))))
    for i, b in enumerate(blocks):
        dest = [np.where(g//n==v)[0] for g,n,v in zip(groups,chunks,b)]
        src = [g[s] % n for g,s,n in zip(groups,dest,chunks)]
        for k, name in enumerate(('uo','vo')):
            spec = meta[name+'/.zarray']
            assert spec['chunks']==chunks.tolist() and spec['dtype'].endswith('i2')
            out[...,k][np.ix_(*dest)] = read(name,*b)[np.ix_(*src)]
        if not i%5:
            print(model,i+1,'/',len(blocks),flush=True)
    a = meta['uo/.zattrs']
    fill = meta['uo/.zarray']['fill_value']
    assert meta['vo/.zattrs']['scale_factor']==a['scale_factor']
    assert not a.get('add_offset',0)
    assert meta['vo/.zarray']['fill_value']==fill
    digest = sha(out.tobytes())
    print(model,digest,fill,a['scale_factor'],flush=True)
    np.savez(D/((output or model)+'.npz'),x=x[groups[3]],y=y[groups[2]],z=z[groups[1]],time=t[groups[0]],
             raw=out,scale=a['scale_factor'],missing=fill)
    return digest


def wind(dates=dates,output='wind'):
    components = []
    for name in ['uwnd','vwnd']:
        f = name+'.10m.gauss.2014.nc'
        fetch(f,'https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2/gaussian_grid/'+f)
        with Dataset(D/f) as ds:
            time = ds['time']
            t = np.array([str(m) for m in num2date(time[:],time.units)],dtype='datetime64[h]')
            I = np.where((t>=dates[0])&(t<=dates[-1]+np.timedelta64(1,'D')))[0]
            lon,lat = ds['lon'][:].data,ds['lat'][:].data
            J = np.where((lat>=-43)&(lat<=-9))[0]
            K = np.where((lon>=64)&(lon<=115))[0]
            arr = ds[name][I,...,J,K].squeeze().astype('f4').filled(np.nan)
            assert np.isfinite(arr).all()
            components.append(arr[:,::-1])
    w = np.stack(components,axis=-1)
    print('wind',t[I][[0,-1]],w.shape,sha(w.tobytes()),flush=True)
    np.savez(D/(output+'.npz'),time=t[I],x=lon[K],y=lat[J][::-1],wind=w)
    return sha(w.tobytes())


if __name__=='__main__':
    import sys
    products = sys.argv[1:] or ['glob','g12','wind']
    for name in products:
        digest = wind() if name=='wind' else ocean(name)
        saved=R/(name+'.sha256')
        if saved.exists() and saved.read_text().strip()!=digest:
            raise ValueError(name+' upstream field changed')
        saved.write_text(digest+'\n')
