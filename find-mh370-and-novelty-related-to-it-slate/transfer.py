"""Can the nearest drifter's error be carried over to a second drifter?"""
from pathlib import Path
import numpy as np
import pandas as pd
from drift import *


def windows(phase=0):
    hashes=pd.read_csv(R/'gdp_hashes.csv').set_index('year')
    data=[]
    for year in range(2011,2018):
        filename=D/f'gdp{year}.csv'
        assert sha(filename.read_bytes())==hashes.loc[year,'sha256']
        d=pd.read_csv(filename,skiprows=[1],dtype={'ID':str})
        data.append(d[d.time.str.endswith('T06:00:00Z')])
    d=pd.concat(data)
    d['day']=(pd.to_datetime(d.time,utc=True).dt.tz_localize(None)-pd.Timestamp(ORIGIN))/pd.Timedelta(1,'D')
    d['loss']=(pd.to_datetime(d.drogue_lost_date,utc=True,errors='coerce').dt.tz_localize(None)-pd.Timestamp(ORIGIN))/pd.Timedelta(1,'D')
    q=d[['ID','day','longitude','latitude']].copy()
    q['day']-=3
    z=d[(d.day%3==.25+phase)&(d.loss>d.day+3)&((d.day< -68)|(d.day>300))]
    z=z.merge(q,on=['ID','day'],suffixes=('','_end'),validate='1:1')
    x=z[['longitude','latitude']].to_numpy()
    y=z[['longitude_end','latitude_end']].to_numpy()
    t=z.day.to_numpy()
    est=track(x,t,t+3,'long',15,0,hours=1)
    az,_,m=WGS.inv(est[:,0],est[:,1],y[:,0],y[:,1])
    z['east']=np.sin(np.radians(az))*m/1000
    z['north']=np.cos(np.radians(az))*m/1000
    print('all eligible, finite forecasts:',len(z),np.isfinite(m).sum())
    return z[np.isfinite(m)].copy()


def neighbours(df):
    samples=[]
    for day,g in df.groupby('day'):
        if len(g)<2: continue
        # Exact WGS84 all pairs, then closest simultaneous control per target.
        xy=g[['longitude','latitude']].to_numpy()
        dd=distance(xy[:,None,:],xy[None,:,:])
        np.fill_diagonal(dd,np.inf)
        i=dd.argmin(1)
        u=g[['east','north','ID','time','day','longitude','latitude']].copy()
        u[['de','dn']]=g[['east','north']].to_numpy()[i]
        u['donor']=g.ID.to_numpy()[i]
        u['km']=dd.min(1)
        u['year']=g.time.str[:4].astype(int)
        samples.append(u)
    a=pd.concat(samples,ignore_index=True)
    a['raw']=np.hypot(a.east,a.north)
    a['full']=np.hypot(a.east-a.de,a.north-a.dn)
    a['amp']=np.hypot(a.de,a.dn)
    a['num']=a.east*a.de+a.north*a.dn
    a['den']=a.amp**2
    return a


def slope(d):
    return d.num.sum()/d.den.sum()


def summary(d):
    if not len(d):return {'n':0}
    years=sorted(d.year.unique())
    yout=np.array([slope(d[d.year!=y]) for y in years]) if len(years)>1 else [np.nan]
    pair=d.ID.where(d.ID<d.donor,d.donor)+'_'+d.ID.where(d.ID>d.donor,d.donor)
    unit=d.groupby(pair)[['num','den']].mean()
    return dict(n=len(d),directions=d.ID.nunique(),pairs=pair.nunique(),days=d.day.nunique(),
        raw_rms=np.sqrt(np.mean(d.raw**2)),full_rms=np.sqrt(np.mean(d.full**2)),
        raw_median=d.raw.median(),full_median=d.full.median(),full_better=(d.full<d.raw).sum(),
        optimum=slope(d),min_delete_year=min(yout),max_delete_year=max(yout),
        pair_weighted=slope(unit))


def run():
    d=neighbours(windows())
    rows=[]
    for lo,hi in [(0,50),(50,100),(100,180),(120,160),(180,250),(250,400),(400,800)]:
        g=d[d.km.between(lo,hi,inclusive='left')]
        for label,u in [('all',g),('large',g[g.amp>=40]),('southern_summer_autumn',g[g.time.str[5:7].astype(int).between(1,5)])]:
            rows.append(dict(min_km=lo,max_km=hi,sample=label,**summary(u)))
    r=pd.DataFrame(rows)
    r.to_csv(R/'transfer.csv',index=False,float_format='%.6f')
    print(r[(r['sample']=='all')|(r.min_km==100)].round(3).to_string(index=False))
    g=d[d.km.between(100,180,inclusive='left')].copy()
    g[['time','ID','donor','km','east','north','de','dn']].to_csv(R/'pairs.csv',index=False,float_format='%.6f')
    tests=[]
    for phase in range(3):
        v=d if not phase else neighbours(windows(phase))
        h=v[v.km.between(100,180,inclusive='left')].copy()
        outside=~h.ID.isin(['300234011279030'])&~h.donor.isin(['300234011279030'])
        for name,mask in [('all',np.ones(len(h),dtype=bool)),('exclude_donor',outside),
                ('southern',h.latitude.between(-36,-25)),('local',h.latitude.between(-34,-24)&h.longitude.between(88,104)),
                ('near_amplitude',h.amp.between(45,90)),('MarApr',h.time.str[5:7].isin(['03','04']))]:
            tests.append(dict(phase=phase,sample=name,**summary(h[mask])))
    pd.DataFrame(tests).to_csv(R/'transfer_sensitivity.csv',index=False,float_format='%.6f')
    years=[]
    for year,z in g.groupby('year'):
        a=slope(g[g.year!=year])
        years.append(dict(year=year,coef_other_years=a,trained_rms=np.sqrt(np.mean((z.east-z.de*a)**2+(z.north-z.dn*a)**2)),**summary(z)))
    pd.DataFrame(years).to_csv(R/'transfer_years.csv',index=False,float_format='%.6f')


if __name__=='__main__':
    run()
