"""Can the wind-correlated part of observed drifter velocity reconcile depths?"""
from datetime import date
import argparse
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
from gdp_history import get_year
from geo import write_csv
from sources import DATA,OUT
from passage import GEOD,fields,FIRST,N,load,simulate,origins
from season import summarize,SIZE,CONFIG,BATCHES

CACHE=DATA/'reference_batches'
TARGET=2014
MODELS=['left10','left20','left10z0','left20z0']
DAYS=508

def interpolate(a,x,y,k):
    # All query times are on one of the original six-hour wind slices.
    i,j=x.astype(int),y.astype(int)
    assert i.min()>=0 and j.min()>=0 and i.max()<a.shape[2]-1 and j.max()<a.shape[1]-1
    u=np.zeros(len(x),complex)
    for dx,wx in [(0,1-(x-i)),(1,x-i)]:
        for dy,wy in [(0,1-(y-j)),(1,y-j)]:
            v=a[k,j+dy,i+dx].astype(float)
            u+=wx*wy*(v[:,0]+1j*v[:,1])
            u[(v==32767).any(axis=1)]=np.nan
    return u

def sea(c,x,y,t):
    i=(t-.5).astype(int)
    f=t-.5-i
    q=(x-40.125)*4
    r=(y+53.875)*4
    return (interpolate(c,q,r,i)*(1-f)+interpolate(c,q,r,i+1)*f)*.001

def observations():
    f=pd.concat([pd.read_csv(get_year(y),skiprows=[1],dtype={'ID':str}) for y in range(2012,2018)])
    f=f.sort_values(['ID','time']).reset_index(drop=True)
    t=(pd.to_datetime(f.time,utc=True).dt.tz_localize(None)-pd.Timestamp(FIRST)).dt.total_seconds().to_numpy()/86400.
    loss=(pd.to_datetime(f.drogue_lost_date,utc=True).dt.tz_localize(None)-pd.Timestamp(FIRST)).dt.total_seconds().to_numpy()/86400.
    x,y=f.longitude.to_numpy(),f.latitude.to_numpy()
    ids=f.ID.to_numpy()
    assert not f.duplicated(['ID','time']).any()
    # Require five consecutive fixes on a complete 00–00 UTC day.
    a=np.flatnonzero((t%1==0)&(t>=1)&(t<N-2)&(x>=48)&(x<=110)&(y>=-45)&(y<=-10))
    a=a[a<len(f)-4]
    a=a[(ids[a]==ids[a+4])&(t[a+4]==t[a]+1)&(loss[a]>t[a]+1)]
    pts=a[:,None]+np.arange(5)
    assert ((t[pts]-t[a,None])==np.arange(5)/4).all()
    x,y,d=x[pts].ravel(),y[pts].ravel(),t[pts].ravel()
    c,w,lat=fields(0)
    wind=interpolate(w,(x-15)/1.875,np.interp(y,lat,np.arange(len(lat))),np.rint(d*4).astype(int))
    def avg(z):
        return np.sum(z.reshape(-1,5)*[.125,.25,.25,.25,.125],axis=1)
    u,v=avg(sea(c,x,y,d)),avg(sea(fields(15)[0],x,y,d))
    x,y=x.reshape(-1,5),y.reshape(-1,5)
    az,_,distance=GEOD.inv(x[:,0],y[:,0],x[:,-1],y[:,-1])
    observed=distance/86400.*np.exp(1j*np.deg2rad(90-az))
    df=pd.DataFrame(dict(ID=ids[a],day=t[a].astype(int),obs=observed,wind=avg(wind),u0=u,u15=v))
    return df.dropna()

def stats(f):
    w=f.wind.to_numpy()
    rows=[]
    for z in [0,15]:
        e=(f.obs-f['u'+str(z)]).to_numpy()
        val=np.conj(w)*e
        a=pd.DataFrame(dict(ID=f.ID,n=1,ww=abs(w)**2,ee=abs(e)**2,along=val.real,left=val.imag))
        a=a.groupby('ID',as_index=False).sum()
        a['depth']=z
        rows.append(a)
    return pd.concat(rows)

def split(f):
    # No observation in 2014 or 2015 is used for fitting. No shared instrument.
    year=pd.DatetimeIndex(pd.Timestamp(FIRST)+pd.to_timedelta(f.day,unit='D')).year
    test=f[year.isin([2014,2015])]
    train=f[~year.isin([2014,2015]) & ~f.ID.isin(test.ID)]
    assert set(train.ID).isdisjoint(test.ID)
    return pd.concat([stats(train).assign(split='train'),stats(test).assign(split='holdout')])

def fit(f):
    coefficients={}
    scores=[]
    for z in [0,15]:
        a=f[(f.depth==z)&(f.split=='train')]
        b=f[(f.depth==z)&(f.split=='holdout')]
        coef=(a.along.sum()+1j*a.left.sum())/a.ww.sum()
        coefficients[z]=coef
        for group in (a,b):
            e=group.ee.sum()
            adj=e+abs(coef)**2*group.ww.sum()-2*(coef.real*group.along.sum()+coef.imag*group.left.sum())
            row=dict(depth=z,split=group.split.iloc[0],instruments=len(group),days=group.n.sum(),
                     fitted_downwind=coef.real,fitted_left=coef.imag,
                     observed_downwind=group.along.sum()/group.ww.sum(),
                     observed_left=group.left.sum()/group.ww.sum(),
                     raw_rms_ms=np.sqrt(e/group.n.sum()),adjusted_rms_ms=np.sqrt(adj/group.n.sum()),
                     improved_ids=int(((group.ww*abs(coef)**2-2*(group.along*coef.real+group.left*coef.imag))<0).sum()))
            scores.append(row)
    return coefficients,pd.DataFrame(scores)

def execute(case):
    m,b,correction=case
    path=CACHE/f'{m}_{b}.csv'
    if path.exists():
        return
    z=simulate(origins(SIZE,18370+b),date(TARGET,3,8),m,seed=508370+b,
               **CONFIG['base'],slip=correction)
    q=summarize(z)
    q.insert(0,'batch',b)
    q.insert(0,'year',TARGET)
    q.insert(0,'model',m)
    q.insert(0,'config','reference')
    q.to_csv(path.with_suffix('.part'),index=False)
    path.with_suffix('.part').replace(path)
    print(m,b,flush=True)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--simulate',action='store_true')
    args=parser.parse_args()
    path=OUT/'drifter_crossproducts.csv'
    if not args.audit:
        a=split(observations())
        a.to_csv(path,index=False,float_format='%.12g')
    coeff,report=fit(pd.read_csv(path,dtype={'ID':str}))
    if not args.audit:
        report.to_csv(OUT/'reference_skill.csv',index=False,float_format='%.10g')
    pd.testing.assert_frame_equal(report,pd.read_csv(OUT/'reference_skill.csv'))
    print(report.to_string(index=False),flush=True)
    if args.simulate:
        CACHE.mkdir(exist_ok=True)
        load()
        origins(1)
        fields(0)
        fields(15)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(execute,[(m,b,coeff[0 if m.endswith('z0') else 15])
                                   for b in range(BATCHES) for m in MODELS]))

if __name__=='__main__':
    main()
