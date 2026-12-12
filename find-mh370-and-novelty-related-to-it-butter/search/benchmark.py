"""Frozen score. Contact coordinates enter only here, after raw image features are computed."""
from .spots import D,R,ROOT
from contacts import contacts
from grid import local
import os,sys
import numpy as np,pandas as pd,rasterio
from scipy.ndimage import convolve
from scipy.spatial import cKDTree
from shapely.geometry import Point
from scipy.stats import rankdata
Q={'FE0019':1,'HH0009':2,'FE0133':3,'FE0152':4}
TEST=[75,150,300]
MEASURES=['fourth','peak','texture']
def norm(a):
    w=np.ones((11,11));w[4:7,4:7]=0
    count=convolve(np.isfinite(a).astype(float),w,mode='constant',cval=0.)
    value=np.log(a+5.)
    total=convolve(np.nan_to_num(value),w,mode='constant',cval=0.)
    score=value-total/np.maximum(1,count)
    score[count<20]=np.nan
    return score
def batch(k,shift):
    a=np.load(D/f'spots_{k}_{shift}.npy',mmap_mode='r')
    with rasterio.open(ROOT/f'{k}.tif') as ds:
        tr=ds.transform
    for r in contacts():
        site=r['CONTACT_RE'].split('_')[0];x,y=r['lonlat']
        j0,i0=(~tr)*(x,y)
        rr=(i0-shift-10)/20;cc=(j0-shift-10)/20
        # +/-12 km, retaining a context margin everywhere around the 8 km test
        g=np.searchsorted(a[:,0], [max(0,rr-125),rr+125])
        v=a[g[0]:g[1]]
        v=v[(v[:,1]>=cc-125)&(v[:,1]<cc+125)]
        if not len(v):continue
        row,col=v[:,:2].astype(int).T
        lon,lat=tr*(col*20+10+shift,row*20+10+shift)
        pts=np.column_stack(local(x,y).transform(lon,lat))
        radius=np.linalg.norm(pts,axis=1)
        if radius.min()>max(TEST):continue
        z=np.full((row.max()-row.min()+1,col.max()-col.min()+1),np.nan)
        idx=(row-row.min(),col-col.min())
        features=[]
        for u in range(3):
            z[idx]=v[:,u+2]/(2 if u==2 else 1)
            features.append(norm(z)[idx])
        vals=np.column_stack(features)
        ok=np.isfinite(vals).all(axis=1)
        okpts=pts[ok]; okval=vals[ok];okrad=radius[ok]
        if not len(okpts) or min(okrad)>max(TEST):continue
        # Counterfactual sites are placed at the same sub-tile offset on the native grid.
        x1=lon+x-(tr*(round(cc)*20+shift+10,round(rr)*20+shift+10))[0]
        y1=lat+y-(tr*(round(cc)*20+shift+10,round(rr)*20+shift+10))[1]
        xy=np.column_stack(local(x,y).transform(x1,y1))
        d=np.linalg.norm(xy,axis=1)
        query=xy[(d>2000)&(d<=8000)]
        if len(query)<100: continue
        tree=cKDTree(okpts)
        for rad in TEST:
            m=okrad<=rad;n=int(m.sum())
            if not n:continue
            pts_near=tree.query_ball_point(query,rad)
            num=np.fromiter(map(len,pts_near),int)
            mask=num==n;match='equal'
            if mask.sum()<100:
                mask=(abs(num-n)<=max(1,int(.2*n)))&(num>0);match='near'
            if mask.sum()<100:continue
            near=np.concatenate(pts_near[mask])
            best=np.maximum.reduceat(okval[near],np.r_[0,num[mask].cumsum()[:-1]],axis=0)
            for j,metric in enumerate(MEASURES):
                value=okval[m,j].max()
                high=(best[:,j]>=value-1e-9).sum()
                yield dict(name=site,wreck=Q.get(site,0),layer=k,shift=shift,radius_m=rad,stat=metric,
                           n_tiles=n,match=match,controls=len(best),at_least_as_high=high,
                           pct_lower=100*(1-high/len(best)),ratio=np.exp(value),
                           peak_distance_m=okrad[m][np.argmax(okval[m,j])])
def run(key):
    df=pd.DataFrame([row for shift in [0,10] for row in batch(key,shift)])
    if len(df):
        df.to_csv(R/f'bench_{key}.csv',index=False,float_format='%.6f')
        z=df[(df.stat=='fourth')&(df.radius_m==150)]
        print(z[z.wreck>0].round(2).to_string(index=False))
        print(z.groupby(['shift','wreck']).pct_lower.agg(['size','median','max']))
    else:print('No eligible locations',key)
if __name__=='__main__':
    for k in sys.argv[1:] or ['tow','auv','gp','dhj']:run(k)
