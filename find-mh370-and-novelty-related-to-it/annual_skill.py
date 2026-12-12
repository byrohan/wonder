"""Do the correct year's currents beat season-matched alternatives for real buoys?"""
from datetime import date
import argparse
import time
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from gdp_history import subset
from passage import simulate,YEARS,GEOD
from sources import DATA,OUT
from geo import write_csv

HORIZONS=[15,60,180,365,508]
DRAWS=512
MODELS={'drogued':['current15'],'undrogued':['wind15','current0','wind0']}
CACHE=DATA/'annual_skill'

def matched(f,year,horizon):
    first=pd.Timestamp(year,3,8)
    last=first+pd.Timedelta(days=horizon)
    a=f[(f.time==first)&f.longitude.between(65,111)&f.latitude.between(-44,-22)].set_index('ID')
    b=f[f.time==last].set_index('ID')
    s=a.index.intersection(b.index)
    v=a.loc[s].copy()
    v[['end_x','end_y']]=b.loc[s,['longitude','latitude']]
    loss=v.drogue_lost_date
    v['state']=np.select([loss==pd.Timestamp('1970-01-01'),loss.isna()|(loss>last),loss<=first],
                         ['change','drogued','undrogued'],default='change')
    return v[v.state!='change'].sort_index()

def chord(p):
    x,y=np.deg2rad(p).T
    return np.column_stack((np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)))*6371.0088

def energy(m,target):
    # U-statistic estimate of E|X-y| - E|X-X'|/2, using 3-D chord distance.
    if len(m)<2:
        return np.nan
    a,b=chord(m),chord(target[None])
    return np.linalg.norm(a-b,axis=1).mean()-.5*pdist(a).mean()

def forecasts(f,h,model,n):
    starts=[]
    for yr in YEARS:
        r=matched(f,yr,h)
        r=r[r.state==('drogued' if model=='current15' else 'undrogued')].copy()
        r['actual']=yr
        starts.append(r)
    df=pd.concat(starts).reset_index()
    if not len(df):
        return
    path=CACHE/f'{model}_{h}_{n}.csv'
    if path.exists():
        return
    a=df[['longitude','latitude']].to_numpy()
    b=df[['end_x','end_y']].to_numpy()
    zero=np.linalg.norm(chord(a)-chord(b),axis=1)
    out=[]
    now=time.monotonic()
    for yr in YEARS:
        z=simulate(np.repeat(a,n,axis=0),date(yr,3,8),model,duration=h,start=0.,
                   walk=9.26,seed=370014+h,monitor=False,subnoise=2).reshape(len(df),n,-1)
        for i,t in enumerate(z):
            q=t[:,:2]
            keep=t[:,3]==0
            out.append(dict(model=model,state=df.state[i],days=h,ID=df.ID[i],actual=df.actual[i],
                       field=yr,n=n,survivors=keep.sum(),stationary=zero[i],
                       score=energy(q[keep],b[i]),frozen_score=energy(q,b[i])))
    pd.DataFrame(out).to_csv(path.with_suffix('.part'),index=False)
    path.with_suffix('.part').replace(path)
    print('windows',len(df),'model',model,'horizon',h,'seconds',round(time.monotonic()-now,1),flush=True)

def evaluate(df,threshold=.90):
    df=df.copy()
    keys=['model','days','ID','actual']
    df['is_target']=df.actual==df.field
    data=[]
    for (model,h),batch in df.groupby(['model','days']):
        for test in ['score','frozen_score']:
            b=batch.set_index(keys)
            assert (b.groupby(level=keys).size()==len(YEARS)).all()
            ok=b.survivors/b.n
            if test=='score':
                b=b[ok.groupby(level=keys).transform('min')>=threshold]
            selected=b[b.is_target]
            rest=b[~b.is_target]
            mean=rest.groupby(level=keys)[test].mean().reindex(selected.index)
            best=rest.groupby(level=keys)[test].min().reindex(selected.index)
            t=selected[['stationary']].copy()
            t['target']=selected[test]
            t['shifted']=mean
            t['beat_mean']=(mean>t.target).astype(float)
            t['beat_all']=(best>t.target).astype(float)
            t['advantage']=mean-t.target
            assert np.isfinite(t.to_numpy()).all()
            # Multiple March 8 starts for the same ID get one total weight.
            by_id=t.groupby(level='ID').mean()
            if not len(by_id):
                data.append(dict(model=model,days=h,test=test,eligible=int(batch.is_target.sum()),
                                 windows=0,ids=0))
                continue
            rng=np.random.default_rng(370508)
            diff=by_id.advantage.to_numpy()
            resample=diff[rng.integers(len(diff),size=(10000,len(diff)))].mean(axis=1)
            data.append(dict(model=model,days=h,test=test,eligible=int(batch.is_target.sum()),
                            windows=len(t),ids=len(by_id),**by_id.mean().round(3).to_dict(),
                            low=round(float(np.quantile(resample,.025)),3),
                            high=round(float(np.quantile(resample,.975)),3)))
    return data

def sensitivity(df):
    for cutoff in (.1,.25,.50,.75,.85,.9,.95):
        for row in evaluate(df[df.days==508],cutoff):
            if row['test']=='score':
                yield {'min_fraction':cutoff,**row}

def run(n):
    CACHE.mkdir(exist_ok=True)
    f=pd.concat([subset(y) for y in range(2012,2018)])
    models=sum(MODELS.values(),[])
    for h in HORIZONS:
        for m in models:
            forecasts(f,h,m,n)
    df=pd.concat([pd.read_csv(p,dtype={'ID':str}) for p in sorted(CACHE.glob(f'*_{n}.csv'))])
    if n==DRAWS:
        df.round(5).to_csv(OUT/'year_forecasts.csv',index=False)
        write_csv('year_skill.csv',evaluate(df.round(5)))
        write_csv('year_retention.csv',list(sensitivity(df.round(5))))
    print(pd.DataFrame(evaluate(df)).query('test=="score"').to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--draws',type=int,default=DRAWS)
    parser.add_argument('--audit',action='store_true')
    args=parser.parse_args()
    if args.audit:
        a=pd.read_csv(OUT/'year_forecasts.csv',dtype={'ID':str})
        s=evaluate(a)
        for rows,name in [(s,'skill'),(list(sensitivity(a)),'retention')]:
            pd.testing.assert_frame_equal(pd.read_csv(OUT/f'year_{name}.csv'),pd.DataFrame(rows),
                                          check_dtype=False,atol=.0011,rtol=0.)
        print(pd.DataFrame(s).query('test=="score"').to_string(index=False))
    else:
        run(args.draws)
