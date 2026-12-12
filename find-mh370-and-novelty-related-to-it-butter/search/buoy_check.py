"""Compare advection at first and last fixes with real 6-hourly instruments."""
from .short_drift import *
from actual import buoy
from datetime import timedelta
def pairs(year,d0,d1):
    p,z=buoy(year)
    expected=pd.read_csv('results/buoy_inputs.csv').set_index('year').loc[year,'sha256']
    assert sha256(p.read_bytes()).hexdigest()==expected
    t0=pd.Timestamp(f'{year}-03-08')+pd.Timedelta(d0,'D')
    t1=pd.Timestamp(f'{year}-03-08')+pd.Timedelta(d1,'D')
    a=z[(z.date==t0)&(z.longitude.between(71,107))&(z.latitude.between(-36.75,-17.0))].copy()
    b=z[z.date==t1][['ID','longitude','latitude']].rename(columns={'longitude':'x1','latitude':'y1'})
    a=a.merge(b,on='ID',how='inner',validate='one_to_one')
    loss=pd.to_datetime(a.drogue_lost_date,utc=True,errors='coerce').dt.tz_localize(None)
    a['state']=np.select([loss<t0,loss>t1,loss.isna()],['off','on','unknown'],default='changing')
    return a
def run(mods=['glob']):
    rows=[];stats=[]
    for model in mods:
        for year in (range(2012,2017) if model=='glob' else [2014]):
            for d0,d1 in [(21.25,24.25),(0,21.25),(0,24.25)]:
                t=pairs(year,d0,d1)
                if not len(t):continue
                x=t.longitude.values;y=t.latitude.values
                u=t.x1.values;v=t.y1.values
                ec,nc=ne(x,y)
                for name in ['static','15m','surface','wind1','wind2']:
                    if name in ('surface',) and year!=2014:continue
                    xx,yy=(x,y) if name=='static' else integrate(x,y,d0,d1,name,model=model,year=year)
                    e=errors(xx,yy,u,v)
                    for j,k in enumerate(t.ID):
                        rows.append(dict(year=year,instrument=k,state=t.state.iat[j],model=model,mode=name,d0=d0,d1=d1,start_km=np.hypot(ec[j],nc[j])/1000,
                            east_km=e[j,0],north_km=e[j,1],error_km=np.linalg.norm(e[j])))
    u=pd.DataFrame(rows)
    u.to_csv(R/'wv_drifter.csv',index=False,float_format='%.6f')
    for key,p in u.groupby(['model','mode','d0','d1','state']):
        for tag,sub in [('all',p),('2014',p[p.year==2014])]:
            q=sub.error_km.dropna()
            if not len(q):continue
            stats.append(dict(zip(('model','mode','d0','d1','state'),key),period=tag,n_total=len(sub),n=len(q),med=q.median(),p90=q.quantile(.9),min_km=sub.start_km.min(),n_instruments=sub.instrument.nunique()))
    z=pd.DataFrame(stats)
    z.to_csv(R/'wv_validation.csv',index=False,float_format='%.4f')
    print(z[(z.state=='on')&z['mode'].isin(['15m','static'])].round(2).to_string(index=False))
    print(u[(u.year==2014)&(u.d0>0)&(u['mode']=='15m')].nsmallest(6,'start_km').round(2).to_string(index=False))
if __name__=='__main__':
    run(['glob','g12']if (D/'g12.npz').exists()else ['glob'])
