"""Targeted numerical and assumption checks at the original report example."""
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from replay import *
from sar import merged,sh
from swaths import CAMERA,project,local,margin

K=8192
NEW=478821
# Stress tests chosen after seeing the central results.
OPTIONS=[
 ('same',2,3,.5,0,0),('fine',4,1,.5,0,0),('midnight',4,1,0,0,0),
 ('left10',4,1,.5,10,0),('right10',4,1,.5,-10,0),
 ('disk',4,1,.5,0,1),('fixed_origin',4,1,.5,0,2)]


def trial(z):
    m,d,sd,opt=z
    name,order,h,shift,theta,init=opt
    p=CAMERA().loc['pooled'].to_numpy()
    row=dict(model=m,depth=d,rms_km=sd,variation=name,n=K)
    results=[]
    polygons=[]
    for law in ('low','high'):
        draw=params(law,sd,K,NEW)
        draw[3][:]=theta
        if init==1:draw[1][:]=np.sqrt(np.random.default_rng(NEW+10).random(K))*500
        if init==2:draw[1].fill(0.)
        q=integrate(EXAMPLE,(m,d,sd,law),draw,order=order,hours=h,shift=shift)
        assert np.isfinite(q).all()
        xy=project(local(q),p)
        v=np.stack([margin(j,u) for j,u in enumerate(xy)])
        vis=(v>=0).sum(axis=0)
        for idx,k in enumerate((0,6,12)):
            row[f'{law}_h{k:02}']=vis[idx].sum()
        row[law+'_seen']=(vis[1]>0).sum()
        results.append(v)
        occ=np.stack([sh.contains_xy(merged()[0][21+j][0],q[j,...,0],q[j,...,1]) for j in range(5)])
        for j,x in enumerate(occ):
            row[f'sar_{law}_d{j}']=x[1].sum()
        row[f'sar_{law}_distinct']=occ[:,1].any(axis=0).sum()
        polygons.append(occ)
    # Same day-time and same erosion for both. Also report the range of
    # differences with times chosen separately per day in the set 0,6,12 UTC.
    a,b=results
    v=((a>=0).astype(float)-(b>=0)).sum(axis=0)[1]
    row['low_minus_high']=v.mean()
    row['mc_se']=v.std(ddof=1)/np.sqrt(K)
    q=np.array([((a>=erosion).astype(float)-(b>=erosion)).mean(axis=-1) for erosion in (-2,0,2)])
    row['worst']=q.min(axis=(0,2)).sum()
    row['best']=q.max(axis=(0,2)).sum()
    a,b=polygons
    v=(a.astype(float)-b).sum(axis=0)[1]
    row['sar_diff']=v.mean()
    row['sar_se']=v.std(ddof=1)/np.sqrt(K)
    q=(a.astype(float)-b).mean(axis=-1)
    row['sar_min']=q.min(axis=1).sum()
    row['sar_max']=q.max(axis=1).sum()
    return row


if __name__=='__main__':
    start=time.monotonic()
    engine()
    for g,_ in merged()[0].values():sh.prepare(g)
    grid('wind')
    for m,d,s in product(MODELS,(0,15),(.5,0)):grid(m,d,s)
    for j in range(5):margin(j,np.array([[182.,185.]]))
    rows=[]
    with ThreadPoolExecutor(3) as pool:
        for z in pool.map(trial,product(MODELS,(0,15),NOISE,OPTIONS)):
            rows.append(z)
            if len(rows)%7==0:
                print(len(rows),round(time.monotonic()-start,1),'s',flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(R/'replay_stress.csv',index=False,float_format='%.7f')
    print(a[['model','depth','rms_km','variation','low_minus_high','mc_se','worst','best']].round(3).to_string(index=False))
