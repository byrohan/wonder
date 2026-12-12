"""Regional daily velocity and temperature grids and six-hour winds, public sources.
Product discovery and chunk layout from Wonder R25 (Cobalt). Independent downloader.
"""
from pathlib import Path
from hashlib import sha256
import time,json,requests,numpy as np,numcodecs
from netCDF4 import Dataset,num2date
F=Path('cache/ocean')
F.mkdir(exist_ok=True,parents=True)
BASE='https://s3.waw3-1.cloudferro.com/mdl-arco-geo-037/arco/MULTIOBS_GLO_PHY_MYNRT_015_003/cmems_obs-mob_glo_phy-cur_my_0.25deg_P1D-m_202411/geoChunked.zarr'
PSL='https://downloads.psl.noaa.gov/Datasets/'
X=np.arange(40.125,112,.25)
Y=np.arange(-49.875,-6,.25)
def currents(level):
    session=requests.Session()
    def read(key):
        dest=F/key.replace('/','-')
        if not dest.exists():
            for k in range(5):
                time.sleep(.8 if k==0 else 7*2**k)
                try:
                    r=session.get(BASE+'/'+key,timeout=(15,60))
                    r.raise_for_status()
                    dest.with_suffix('.writing').write_bytes(r.content)
                    dest.with_suffix('.writing').replace(dest)
                    break
                except requests.RequestException:
                    if k==4:raise
        return dest.read_bytes()
    meta=json.loads(read('.zmetadata'))['metadata']
    def array(key,index):
        m=meta[key+'/.zarray']
        assert m['compressor']['id']=='blosc' and m['order']=='C'
        raw=numcodecs.Blosc().decode(read(key+'/'+index))
        return np.frombuffer(raw,m['dtype']).reshape(m['chunks'])
    lon,lat,depth,hour=[array(k,'0') for k in ('longitude','latitude','elevation','time')]
    dt=np.datetime64('1950-01-01T00')+hour.astype('timedelta64[h]')
    x0=np.searchsorted(lon,X[0]);y0=np.searchsorted(lat,Y[0])
    assert np.array_equal(lon[x0:x0+len(X)],X) and np.array_equal(lat[y0:y0+len(Y)],Y)
    assert x0%16==y0%16==0
    print(dt[2264*3],dt[2264*4-1],depth,x0,y0,flush=True)
    zi=int(np.where(depth==-level)[0][0])
    for name in ['uo','vo']:
        assert meta[name+'/.zarray']['chunks']==[2264,1,16,16]
        assert meta[name+'/.zarray']['fill_value']==32767
        assert meta[name+'/.zattrs']['scale_factor']==.001
    for j in range(y0//16,(y0+len(Y))//16):
        for i in range(x0//16,(x0+len(X))//16):
            for name in ['uo','vo']:array(name,f'3.{zi}.{j}.{i}')
        print('complete depth',level,'band',j,flush=True)
    for year in [2014,2013,2015,2012,2016]:
        t=np.datetime64(f'{year}-03-06')+np.arange(515).astype('timedelta64[D]')
        ix=np.searchsorted(dt,t)
        assert np.array_equal(dt[ix].astype('datetime64[D]'),t) and np.all(ix//2264==3)
        a=np.empty((len(t),len(Y),len(X),2),dtype='i2')
        for y in range(0,len(Y),16):
            for x in range(0,len(X),16):
                for k,name in enumerate(['uo','vo']):
                    a[:,y:y+16,x:x+16,k]=array(name,f'3.{zi}.{(y+y0)//16}.{(x+x0)//16}')[ix%2264,0]
        print(year,level,sha256(a).hexdigest(),flush=True)
        if year==2014 or level==15:np.save(F/f'current{level}_{year}.npy',a)
if __name__=='__main__':
    import sys
    for dep in sys.argv[1:]:currents(int(dep))
