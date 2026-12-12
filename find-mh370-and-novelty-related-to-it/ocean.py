"""Reproducible public Copernicus Marine daily current subsets (no account needed).

Fetch time-chunked ARCO v2 arrays referenced by the product STAC records.
Use one request at a time and cache local crops. No credentials or uploads.
"""
from datetime import date,timedelta
import json
from pathlib import Path
import time
import numpy as np
import numcodecs
import requests

from sources import DATA, digest

URLS={
    'globcurrent': 'https://s3.waw3-1.cloudferro.com/mdl-arco-time-037/arco/MULTIOBS_GLO_PHY_MYNRT_015_003/cmems_obs-mob_glo_phy-cur_my_0.25deg_P1D-m_202411/timeChunked.zarr',
    'glorys': 'https://s3.waw3-1.cloudferro.com/mdl-arco-time-025/arco/GLOBAL_MULTIYEAR_PHY_001_030/cmems_mod_glo_phy_my_0.083deg_P1D-m_202311/timeChunked.zarr',
}
FIRST=date(2014,2,28)
LAST=date(2014,5,1)
BOX=(66.,-50.,119.,-11.)

class Ocean:
    def __init__(self,product):
        self.name=product
        self.root=DATA/product
        self.root.mkdir(exist_ok=True,parents=True)
        self.client=requests.Session()
        self.meta=json.loads(self.get(".zmetadata"))["metadata"]
        self.lon,self.lat,self.z,self.hours=[self.chunk(k,'0') for k in ['longitude','latitude','elevation','time']]
        self.dates=(np.datetime64('1950-01-01T00')+self.hours.astype('timedelta64[h]'))
        # Both stores use negative numerical elevations, even for the converted
        # GLORYS depth axis. Select by absolute distance below sea level.
        assert np.all(self.z<=0)
        self.depth=np.abs(self.z)
        self.i0,self.i1=np.searchsorted(self.lon,[BOX[0],BOX[2]])
        self.j0,self.j1=np.searchsorted(self.lat,[BOX[1],BOX[3]])
        self.ix15=int(np.argmin(abs(self.depth-15)))
        self.ix0=int(np.argmin(abs(self.depth)))
        assert self.depth[self.ix0]<1 and 13<=self.depth[self.ix15]<=17
        print(product,self.depth[[self.ix0,self.ix15]],"m",flush=True)
        np.savez(self.root/"axes.npz",x=self.lon[self.i0:self.i1],y=self.lat[self.j0:self.j1],
                 depths=self.depth[[self.ix0,self.ix15]])

    def get(self,key):
        path=self.root/key.replace('/','-')
        if path.exists() and "/" not in key:
            return path.read_bytes()
        for i in range(5):
            time.sleep(0.75)
            try:
                r=self.client.get(URLS[self.name]+'/'+key,timeout=(20,90))
                r.raise_for_status()
                if "/" not in key:
                    path.write_bytes(r.content)
                return r.content
            except requests.RequestException:
                if i==4 or (getattr(locals().get('r'),'status_code',0) in (401,403,404)):
                    raise
                time.sleep(10*2**i)

    def chunk(self,var,idx):
        m=self.meta[var+"/.zarray"]
        assert m['order']=='C' and m['compressor']['id']=='blosc'
        payload=self.get(var+'/'+idx)
        raw=numcodecs.Blosc().decode(payload)
        return np.frombuffer(raw,dtype=m['dtype']).reshape(m['chunks'])

    def field(self,var,t,depth):
        m=self.meta[var+'/.zarray']
        attr=self.meta[var+'/.zattrs']
        assert attr['_ARRAY_DIMENSIONS']==['time','elevation','latitude','longitude']
        one,two,h,w=m['chunks']
        assert one==two==1 and attr['units'] in ('m/s','m s-1')
        data=np.empty((self.j1-self.j0,self.i1-self.i0),np.float32)
        for j in range(self.j0//h,(self.j1-1)//h+1):
            for i in range(self.i0//w,(self.i1-1)//w+1):
                raw=self.chunk(var,f'{t}.{depth}.{j}.{i}')[0,0]
                l,r=max(self.i0,i*w),min(self.i1,(i+1)*w)
                a,b=max(self.j0,j*h),min(self.j1,(j+1)*h)
                sub=raw[a-j*h:b-j*h,l-i*w:r-i*w]
                data[a-self.j0:b-self.j0,l-self.i0:r-self.i0]=np.where(
                    sub==m['fill_value'],np.nan,sub*attr['scale_factor']+attr.get('add_offset',0))
        return data

    def day(self,when,level):
        path=self.root/f'{when}-{level}.npy'
        if path.exists():
            return
        t=int(np.searchsorted(self.dates,np.datetime64(when)))
        assert self.dates[t]==np.datetime64(when)
        d=self.ix0 if level==0 else self.ix15
        uv=np.stack([self.field(key,t,d) for key in ('uo','vo')])
        assert np.isfinite(uv).mean()>.7 and np.nanmax(abs(uv))<8
        tmp=path.with_suffix(".part")
        with tmp.open("wb") as f:
            np.save(f,uv,allow_pickle=False)
        tmp.replace(path)

def fetch(focus=False):
    datasets=[Ocean(k) for k in ['globcurrent','glorys']]
    # Prioritise the observation window, then extend for independent drifter tests.
    days=[FIRST+timedelta(days=i) for i in range((LAST-FIRST).days+1)]
    days.sort(key=lambda d:not date(2014,3,6)<=d<=date(2014,3,25))
    for d in days:
        if focus and not date(2014,3,7)<=d<=date(2014,3,24):
            continue
        for ds in datasets:
            for level in [0,15]:
                ds.day(d,level)
        print("complete",d,flush=True)

if __name__=="__main__":
    fetch()
