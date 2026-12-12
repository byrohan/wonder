"""Fresh native reads, synthetic tile tests, geometry, and local alternate-imagery checks."""
from visibility import compile_core,measure,D,R
from quality_control import project,dist_r6,features
from grid import open_all,local,take
from lines import nearest,points,envelope,pos
from detail_map import grow
from shiplegs import segments as voyages
from direct_check import segments_km,segments,rectangle,P,B
from survey_arc import ga,closest
from contacts import arc
import rasterio as rio
import shapely as sh
import numpy as np
import pandas as pd
import json
def native(a):
    z=a[(a>0)&(a<256)].astype(float)
    if len(z)==0: return np.zeros(10)
    assert (z==z.astype(int)).all()
    diff=[]
    for x in [a,a.T]:
        u,v=x[1:].astype(float),x[:-1].astype(float)
        ok=(u>0)&(u<256)&(v>0)&(v<256)
        diff.extend(np.abs(u[ok]-v[ok]))
    n=np.bincount(z.astype(int))
    return np.array([len(z),np.count_nonzero(n),n.max(),np.nan,np.sort(z)[len(z)//20],np.sort(z)[-1-len(z)//20],
                     z.mean(),z.std(),np.mean(diff) if diff else 0,np.mean(np.array(diff)==0) if diff else 0])
def test():
    f=compile_core()
    rng=np.random.default_rng(506)
    for n in (4,20,25):
        a=rng.integers(0,257,(6*n,6*n),dtype=np.uint16)
        a[:n,:n]=0;a[n:2*n,:n]=256;a[2*n:3*n,:n]=243;a[0,n]=255
        b=measure(f,a,n)
        check=[0,1,2,4,5,6,7,8,9]
        for (i,j) in np.ndindex(6,6):
            v=native(a[i*n:(i+1)*n,j*n:(j+1)*n])
            np.testing.assert_allclose(b[i,j,check],v[check],atol=2e-5)
    data=open_all()
    for off in (0,10):
        d=pd.read_csv(D/f'blocks{off}.csv')
        for k,im in data.items():
            a=np.load(D/f'{k}_20_{off}.npy',mmap_mode='r')
            for i in rng.integers(0,len(a),size=30):
                r,c=map(int,a[i,:2]*20+off)
                z=im.read(1,window=((r,r+20),(c,c+20)))
                np.testing.assert_allclose(a[i,2:][check],native(z)[check],atol=2e-5)
            u=d[(d.layer==k)&d.single]
            for _,row in u.sample(n=min(30,len(u)),random_state=44).iterrows():
                x,y=im.transform*(np.meshgrid(*[np.arange(20)+.5+off+20*v for v in [row.col,row.row]]))
                for s,t in data.items():
                    if s==k:continue
                    assert not take(t,x,y).any()
        print('verified',off,flush=True)
    return data
def check_patches(data):
    ps=json.loads((R/'patches.geojson').read_text())['features']
    z=[];pairs=[]
    for feat in ps:
        g=sh.geometry.shape(feat['geometry']);m=feat['properties']
        x,y=m['lon'],m['lat']
        assert g.is_valid and g.contains(sh.Point(x,y))
        for k,im in data.items():
            a,b,c,d=g.bounds
            y0,x0=im.index(a,d);y1,x1=im.index(c,b)
            y0,x0=max(0,y0),max(0,x0);y1,x1=min(y1+1,im.height),min(x1+1,im.width)
            count=valid=peak=0
            if y0<y1 and x0<x1:
                w=im.read(1,window=((y0,y1),(x0,x1)))
                lon,lat=im.transform*(np.arange(x0,x1)[None,:]+.5,np.arange(y0,y1)[:,None]+.5)
                sample=w[sh.contains_xy(g,lon,lat)]
                count=len(sample)
                sample=sample[(sample>0)&(sample<256)]
                valid=len(sample)
                if valid:peak=np.bincount(sample).max()
            z.append(dict(id=m['id'],layer=k,total=count,present=valid,most_common_count=peak))
            if m['method']=='single' and k!=m['layer']:assert valid==0
            if k==m['layer'] or (m['method']=='dual' and k=='auv'):assert valid==count and valid>0
        if m['id'] in ['T1','T2']:
            for e in (150,300,500):
                pairs.append(dict(id=m['id'],extra_m=e,number_NW=' '.join(map(str,nearest(envelope(points(),e),pos((x,y)))))))
    pd.DataFrame(pairs).to_csv(R/'records_index.csv',index=False)
    print(pd.DataFrame(z).to_string(index=False))
    pd.DataFrame(z).to_csv(R/'native_check.csv',index=False)
def overlap(data):
    d=pd.read_csv(D/'blocks0.csv')
    t=d[(d.layer=='tow')].copy()
    groups=grow(t,diag=True,minimum=10)
    records=[]
    for name,x,y in [('T1',88.34104,-37.87465),('T2',88.29413,-37.93828)]:
        a=min(groups,key=lambda u:((u.lon-x)**2+(u.lat-y)**2).min())
        for row in a.itertuples():
            u=np.arange(20)+.5
            lon,lat=data['tow'].transform*(row.col*20+u[None,:],row.row*20+u[:,None])
            w=take(data['auv'],lon,lat)
            if w.min()==0:continue
            v=native(w)
            records.append(dict(group=name,lon=row.lon,lat=row.lat,tow_span=row.span,auv_span=v[5]-v[4],tow_unique=row.unique,auv_unique=v[1],tow_grad=row.gradient,auv_grad=v[8]))
        print(name,'contiguous low tow group',len(a))
    df=pd.DataFrame(records)
    if len(df):
        print(df.groupby('group').size(),df.groupby('group').median().round(2))
        df.to_csv(R/'adjacent.csv',index=False,float_format='%.7f')
def surface():
    z=[];ts=list(voyages())
    for idx,((a,b),seg) in enumerate(zip(segments_km,segments),1):
        start,end,ne,nw,box=rectangle(seg,a*1000,b*1000)
        for name,t,xy,hh,kn,good in ts:
            coords=np.column_stack(P(*xy.T))
            legs=sh.linestrings(np.stack([coords[:-1],coords[1:]],axis=1)[good])
            ds=sh.distance(legs,box)
            if not len(ds) or ds.min()>30000:continue
            j=ds.argmin()
            z.append(dict(id='L'+str(idx),trip=name,utc_start=t[:-1][good][j],utc_end=t[1:][good][j],km=ds[j]/1000,knots=kn[good][j],
                          fix_min_km=sh.distance(sh.points(coords),box).min()/1000))
    df=pd.DataFrame(z);print(df.to_string(index=False))
    df.to_csv(R/'windows.csv',index=False,float_format='%.5f')
if __name__=='__main__':
    da=test();check_patches(da);overlap(da);surface()
