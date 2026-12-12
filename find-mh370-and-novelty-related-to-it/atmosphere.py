"""Extract six-hourly 10 m stress-equivalent wind and wave Stokes drift."""
import numpy as np
from ocean import Ocean,URLS,DATA,FIRST,LAST,date,timedelta,requests,json

URLS.update({
    'wind':'https://s3.waw3-1.cloudferro.com/mdl-arco-time-062/arco/WIND_GLO_PHY_L4_MY_012_006/cmems_obs-wind_glo_phy_my_l4_0.125deg_PT1H_202211/timeChunked.zarr',
    'stokes':'https://s3.waw3-1.cloudferro.com/mdl-arco-time-032/arco/GLOBAL_MULTIYEAR_WAV_001_032/cmems_mod_glo_wav_my_0.2deg_PT3H-i_202411/timeChunked.zarr',
})

class Surface(Ocean):
    def __init__(self,product):
        self.name=product
        self.root=DATA/product
        self.root.mkdir(parents=True,exist_ok=True)
        self.client=requests.Session()
        self.meta=json.loads(self.get(".zmetadata"))["metadata"]
        self.lon,self.lat=[self.chunk(k,'0') for k in ['longitude','latitude']]
        m=self.meta['time/.zarray']
        times=np.concatenate([self.chunk('time',str(i)) for i in range((m['shape'][0]-1)//m['chunks'][0]+1)])[:m['shape'][0]]
        unit,origin=self.meta['time/.zattrs']['units'].split(" since ")
        self.dates=np.datetime64(origin)+times.astype('timedelta64['+{'hours':'h','seconds':'s'}[unit]+']')
        self.keys=['eastward_wind','northward_wind'] if product=='wind' else ['VSDX','VSDY']
        self.i0,self.i1=np.searchsorted(self.lon,[77,119])
        self.j0,self.j1=np.searchsorted(self.lat,[-50,-11])
        assert self.i0<self.i1 and self.j0<self.j1
        print(product,self.dates[0],self.dates[-1],self.i0,self.i1,self.j0,self.j1,flush=True)
        np.savez(self.root/"axes.npz",x=self.lon[self.i0:self.i1],y=self.lat[self.j0:self.j1])

    def field(self,var,t):
        m=self.meta[var+'/.zarray']
        attr=self.meta[var+'/.zattrs']
        assert attr['_ARRAY_DIMENSIONS']==['time','latitude','longitude']
        one,h,w=m['chunks']
        assert one==1 and attr['units'] in ('m/s','m s-1','m s**-1')
        data=np.empty((self.j1-self.j0,self.i1-self.i0),np.float32)
        for j in range(self.j0//h,(self.j1-1)//h+1):
            for i in range(self.i0//w,(self.i1-1)//w+1):
                raw=self.chunk(var,f'{t}.{j}.{i}')[0]
                l,r=max(self.i0,i*w),min(self.i1,(i+1)*w)
                a,b=max(self.j0,j*h),min(self.j1,(j+1)*h)
                sub=raw[a-j*h:b-j*h,l-i*w:r-i*w]
                data[a-self.j0:b-self.j0,l-self.i0:r-self.i0]=np.where(
                    sub==m['fill_value'],np.nan,sub*attr['scale_factor']+attr.get('add_offset',0))
        return data

    def day(self,when):
        for hr in [0,6,12,18]:
            path=self.root/f'{when}-{hr}.npy'
            if path.exists():
                continue
            target=np.datetime64(when)+np.timedelta64(hr,'h')
            t=int(np.searchsorted(self.dates,target))
            assert self.dates[t]==target, (target,self.dates[t])
            xy=np.stack([self.field(key,t) for key in self.keys])
            assert np.isfinite(xy).mean()>.7 and np.nanmax(abs(xy))<(55 if self.name=='wind' else 3)
            tmp=path.with_suffix(".part")
            with tmp.open("wb") as f:
                np.save(f,xy,allow_pickle=False)
            tmp.replace(path)

def fetch_surface(focus=False):
    products=[Surface(k) for k in ['wind','stokes']]
    days=[FIRST+timedelta(days=i) for i in range((LAST-FIRST).days+1)]
    days.sort(key=lambda d:not date(2014,3,6)<=d<=date(2014,3,25))
    for d in days:
        if focus and not date(2014,3,7)<=d<=date(2014,3,24):
            continue
        for p in products:
            p.day(d)
        print('complete',d,flush=True)

if __name__=="__main__":
    fetch_surface()
