"""Small crops from public Copernicus Marine time-chunked products.
Public product locations from Cobalt R18, independent extraction and scoring.
"""
import argparse
import json
from itertools import product
from io import BytesIO

from numcodecs import Blosc
import numpy as np
from acquire import fetch,D,R,sha
from fields import ocean

ROOT='https://s3.waw3-1.cloudferro.com/mdl-arco-time-'
WAVE=ROOT+'032/arco/GLOBAL_MULTIYEAR_WAV_001_032/cmems_mod_glo_wav_my_0.2deg_PT3H-i_202411/timeChunked.zarr'
WIND=ROOT+'062/arco/WIND_GLO_PHY_L4_MY_012_006/cmems_obs-wind_glo_phy_my_l4_0.125deg_PT1H_202211/timeChunked.zarr'
DATES=np.arange('2014-03-07','2014-05-01',dtype='datetime64[D]')
BOX=(-44,-12,67,116)
GDP='https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?ID,time,latitude,longitude,drogue_lost_date&time>=2014-03-07T00:00:00Z&time<=2014-04-30T00:00:00Z&latitude>=-50&latitude<=-11&longitude>=77&longitude<=119'


def drifters():
    return fetch('extended_gdp.csv',GDP)


def surface(kind):
    iswave=kind=='waves'
    base=WAVE if iswave else WIND
    var=['VSDX','VSDY'] if iswave else ['eastward_wind','northward_wind']
    def load(path):
        return fetch(var[0]+'/'+path,base+'/'+path,limit=6_000_000)
    z=json.loads(load('.zmetadata'))['metadata']
    def block(key,*index):
        spec=z[key+'/.zarray']
        assert spec['compressor']['id']=='blosc' and not spec['filters']
        data=load(key+'/'+'.'.join(map(str,index)))
        return np.frombuffer(Blosc().decode(data),dtype=spec['dtype']).reshape(spec['chunks'])
    def axis(key):
        spec=z[key+'/.zarray']
        n=spec['shape'][0]
        return np.concatenate([block(key,i) for i in range((n-1)//spec['chunks'][0]+1)])[:n]
    x,y,t=map(axis,['longitude','latitude','time'])
    unit,epoch=z['time/.zattrs']['units'].split(' since ')
    t=np.datetime64(epoch)+t.astype('timedelta64['+dict(hours='h',seconds='s')[unit]+']')
    dates=np.arange(np.datetime64('2014-03-08T00'),np.datetime64('2014-04-28T18'),np.timedelta64(6,'h')) if iswave else np.concatenate([
        np.arange(np.datetime64(d,'h'),np.datetime64(d,'h')+np.timedelta64(361,'h'),np.timedelta64(6,'h'))
        for d in ('2014-03-08','2014-03-25','2014-04-10')])
    k=np.searchsorted(t,dates)
    assert (t[k]==dates).all()
    xi=np.flatnonzero((x>=77)&(x<119))
    yi=np.flatnonzero((y>=-50)&(y<-11))
    result=np.empty((len(k),len(yi),len(xi),2),dtype=np.int16)
    _,h,w=z[var[0]+'/.zarray']['chunks']
    print('Fetching',kind,t[k[[0,-1]]],result.shape,np.unique(yi//h),np.unique(xi//w),flush=True)
    for i,idx in enumerate(k):
        for u,v,j in product(np.unique(yi//h),np.unique(xi//w),(0,1)):
            rows=np.flatnonzero(yi//h==u)
            cols=np.flatnonzero(xi//w==v)
            values=block(var[j],idx,u,v)[0]
            result[i,:,:,j][np.ix_(rows,cols)]=values[np.ix_(yi[rows]%h,xi[cols]%w)]
        if i%10==0:print(kind,i+1,'/',len(k),flush=True)
    def both(prop,attr='zattrs'):
        a,b=[z[i+'/.'+attr][prop] for i in var]
        assert a==b
        return a
    assert not z[var[0]+'/.zattrs'].get('add_offset',0)
    np.savez(D/(kind+'.npz'),raw=result,x=x[xi],y=y[yi],time=dates,scale=both('scale_factor'),
             missing=both('fill_value','zarray'))
    return sha(result.tobytes())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('parts',nargs='*')
    for k in p.parse_args().parts or ['gdp','waves','check_glob','check_g12','check_wind']:
        if k=='gdp':digest=sha(drifters())
        elif k.startswith('check_') and k!='check_wind':
            digest=ocean(k[6:],DATES,output=k,bounds=BOX)
        else:digest=surface(k)
        print(k,digest,flush=True)
        saved=R/('extended_gdp.sha256' if k=='gdp' else k+'.sha256')
        if saved.exists() and saved.read_text().strip()!=digest:raise ValueError(k+' upstream changed')
        saved.write_text(digest+'\n')
