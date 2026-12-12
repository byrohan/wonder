"""Independent GLORYS12 crop for the WorldView dates. Product path from Cobalt's ocean.py."""
from .download import get,NET,total
from .terrain_grid import R,D
import json,numpy as np,time,hashlib
from numcodecs import Blosc
from requests.exceptions import RequestException
URL='https://s3.waw3-1.cloudferro.com/mdl-arco-time-025/arco/GLOBAL_MULTIYEAR_PHY_001_030/cmems_mod_glo_phy_my_0.083deg_P1D-m_202311/timeChunked.zarr'
def main():
    m=json.loads(get('glorys_meta.json',URL+'/.zmetadata').read_bytes())['metadata']
    def chunk(k,idx):
        name='g12_'+k+'_'+idx
        for attempt in range(3):
            if not (NET/name).exists():time.sleep(.75+attempt*5)
            try:
                q=get(name,URL+'/'+k+'/'+idx,limit=2200000,timeout=45)
                break
            except RequestException:
                if attempt==2:raise
        fld=m[k+'/.zarray']
        assert fld['order']=='C' and fld['compressor']['id']=='blosc'
        data=Blosc().decode(q.read_bytes())
        return np.frombuffer(data,dtype=fld['dtype']).reshape(fld['chunks'])
    x,y,h,t=[chunk(k,'0')for k in ('longitude','latitude','elevation','time')]
    t=np.datetime64('1950-01-01T00')+t.astype('timedelta64[h]')
    ix=np.where((x>=69)&(x<=113))[0];iy=np.where((y>=-37.25)&(y<=-15))[0]
    lev=np.array([np.argmin(np.abs(h+d)) for d in [0,15]])
    target=np.datetime64('2014-03-07')+np.arange(27)
    it=np.searchsorted(t,target)
    assert np.array_equal(t[it],target)
    print(x[ix[[0,-1]]],y[iy[[0,-1]]],h[lev],t[it[[0,-1]]],flush=True)
    assert ix.max()//2048==ix.min()//2048==1 and iy.max()//512==iy.min()//512==1
    raw=np.empty((2,len(it),len(iy),len(ix),2),dtype='i2')
    names=[]
    for j,z in enumerate(lev):
        for a in range(len(it)-1,-1,-1):
            for k,ch in enumerate(['uo','vo']):
                f=m[ch+'/.zarray'];p=m[ch+'/.zattrs']
                assert f['chunks']==[1,1,512,2048]and f['fill_value']==-32767 and p['scale_factor']==.0006103701889514923 and p['add_offset']==0.
                u=chunk(ch,f'{it[a]}.{z}.1.1')
                v=u[0,0,iy.min()-512:iy.max()+1-512,ix.min()-2048:ix.max()+1-2048]
                raw[j,a,:,:,k]=v
                names.append((str(target[a]),j,ch,hashlib.sha256(v.copy()).hexdigest()))
            if a%3==0:print('depth',j,'day',target[a],total(),'bytes so far',flush=True)
    np.savez(D/'g12.npz',data=raw,lon=x[ix],lat=y[iy],depth=h[lev],date=target)
    with (R/'g12_hashes.csv').open('w') as f:
        print('date,index,variable,sha256',file=f)
        for item in names:print(*item,sep=',',file=f)
if __name__=='__main__':main()
