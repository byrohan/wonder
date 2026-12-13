"""Observed and modelled drifter positions in the day-labelled AMSA search areas."""
from io import BytesIO
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from sar import merged,sh,dense,local
from wave_fields import drifters
from drift import R,track,sha,distance,on_arc

BUOY='300234011279030'
MODES=[('rest',0,0)]+list(product(['april_glob','april_g12'],[0,15],[0,1.2,3]))


def fixes():
    b=drifters()
    assert sha(b)==(R/'extended_gdp.sha256').read_text().strip()
    a=pd.read_csv(BytesIO(b),skiprows=[1],dtype={'ID':str})
    for k in ('time','drogue_lost_date'):
        a[k]=(pd.to_datetime(a[k],utc=True,errors='coerce')-pd.Timestamp('2014-03-08',tz='UTC'))/pd.Timedelta(days=1)
    assert not a.duplicated(['ID','time']).any()
    return a


def state(loss,t0,t1):
    return np.select([loss.isna()|(loss==(pd.Timestamp('1970-01-01')-pd.Timestamp('2014-03-08')).days),loss>t1,loss<=t0],['unknown','on','off'],default='change')


def inside(x,a):
    return sh.contains_xy(a,x[...,0],x[...,1])


def in_mapped_area(x,a):
    g=sh.transform(dense(a),local)
    z=sh.points(local(x))
    d=sh.distance(g.boundary,z)
    h=inside(x,a)
    return np.where(h,d,-d)


def truth(obs):
    rows=[]
    for d,(g,fresh) in merged()[0].items():
        q=obs[(obs.time>=d-1)&(obs.time<d)].copy()
        x=q[['longitude','latitude']].to_numpy()
        q['day']=d
        q['hour']=np.rint((q.time-d+1)*24).astype(int)
        q['in_raw']=inside(x,g).astype(int)
        q['in_first']=inside(x,fresh).astype(int)
        q['margin_km']=in_mapped_area(x,g)
        q['state']=state(q.drogue_lost_date,q.time,q.time)
        rows.append(q)
    a=pd.concat(rows,ignore_index=True)
    print('fixes',len(a),'inside',a.in_raw.sum(),'at 06',a[a.hour==6].in_raw.sum(),
          'unique IDs inside',a.loc[a.in_raw==1,'ID'].nunique())
    keep=(a.in_raw==1)|((a.ID==BUOY)&a.day.between(21,25))
    a.loc[keep,['day','hour','ID','longitude','latitude','state','margin_km','in_raw','in_first']].to_csv(
        R/'observed_inside.csv',index=False,float_format='%.6f')
    return a


def matched(obs,target):
    rows=[]
    for code,lag in [('march8',None),('lag15',15),('lag3',3)]:
        for d,a in target[target.hour==6].groupby('day'):
            t1=d-1+.25
            t0=t1-lag if lag else 0.
            if t0<0:continue
            src=obs[obs.time==t0][['ID','longitude','latitude','drogue_lost_date']]
            src=src[src.longitude.between(69,110)&src.latitude.between(-39,-14)]
            a=a.drop(columns=['state','drogue_lost_date']).merge(src,on='ID',suffixes=['_end',''],validate='1:1')
            a['state']=state(a.drogue_lost_date,t0,t1)
            a['t0']=t0
            a['start']=code
            rows.append(a)
    return pd.concat(rows,ignore_index=True)


def forecast(a):
    p=a[['longitude','latitude']].to_numpy()
    dest=a[['longitude_end','latitude_end']].to_numpy()
    keep=['start','day','ID','state','in_raw','in_first','margin_km']
    rows=[]
    for model,depth,wind in MODES:
        r=a[keep].copy()
        r['model']=model.removeprefix('april_')
        r['depth']=depth
        r['wind']=wind
        q=p if model=='rest' else track(p,a.t0.to_numpy(),a.time.to_numpy(),model,depth,wind,hours=1)
        r['error_km']=distance(dest,q)
        r['finite']=np.isfinite(q).all(axis=1)
        r['guess_raw']=0
        r['guess_first']=0
        for d,b in r.groupby('day'):
            g,u=merged()[0][d]
            r.loc[b.index,'guess_raw']=inside(q[b.index],g).astype(int)
            r.loc[b.index,'guess_first']=inside(q[b.index],u).astype(int)
        r['pred_lon']=q[:,0]
        r['pred_lat']=q[:,1]
        rows.append(r)
    z=pd.concat(rows)
    # Require every forecast finite for the common sample.
    z['common']=z.groupby(['start','day','ID']).finite.transform('all')
    z.to_csv(R/'buoy_forecasts.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0))
    return z


def evaluate(z):
    valid=z[z.common&z.state.isin(['on','off'])]
    cols=['start','model','depth','wind','state']
    rows=[]
    for k,t in valid.groupby(cols):
        for rule in ('raw','first'):
            obs=t['in_'+rule]==1
            pred=t['guess_'+rule]==1
            rows.append(dict(**dict(zip(cols,k)),rule=rule,n=len(t),ids=t.ID.nunique(),
                    inside=obs.sum(),predicted=pred.sum(),correct=(obs&pred).sum(),miss=(obs&~pred).sum(),
                    false_alarm=(~obs&pred).sum(),median_km=t.error_km.median()))
    q=pd.DataFrame(rows)
    q.to_csv(R/'buoy_confusion.csv',index=False,float_format='%.6f')
    print(q.query('rule=="raw" and (model=="rest" or (wind==0 and ((depth==15 and state=="on") or (depth==0 and state=="off"))))').round(2).to_string(index=False))
    print(z[(z.in_raw==1)&(z.start=='march8')&(z.model=='rest')][['ID','day','state','common']].to_string(index=False))


def case_test(obs):
    z=obs[obs.ID==BUOY].set_index('time')
    p=z.loc[0,['longitude','latitude']].to_numpy(dtype=float)
    near=minimize_scalar(lambda s:distance(p,on_arc(s)),bounds=(26,36),method='bounded')
    print('launch',p,'km from arc',near.fun,'at',near.x)
    times=(np.arange(20,25)[:,None]+np.arange(4)/4)
    dest=z.loc[times.ravel(),['longitude','latitude']].to_numpy().reshape(5,4,2)
    rows=[]
    for m,h,shift in product(['april_g12','april_glob'],[1,3],[0,.5]):
        q=track(p,0,times,m,15,0,shift=shift,hours=h)
        for j,g in enumerate([merged()[0][k][0] for k in range(21,26)]):
            e=distance(q[j],dest[j])
            s=in_mapped_area(q[j],g)
            for i in range(4):
                rows.append(dict(model=m[6:],hours=h,field_day=shift,day=21+j,hour=i*6,
                   longitude=q[j,i,0],latitude=q[j,i,1],inward_km=s[i],error_km=e[i]))
    a=pd.DataFrame(rows)
    a.to_csv(R/'buoy_local.csv',index=False,float_format='%.7f')
    print(a[a.day==24].groupby('model')[['inward_km','error_km']].agg(['min','max']).round(3))


if __name__=='__main__':
    obs=fixes()
    a=truth(obs)
    b=matched(obs,a)
    z=forecast(b)
    evaluate(z)
    case_test(obs)
