"""Move the nine located 29 March RNZAF entries to WorldView's 1 April pass."""
from itertools import product

import pandas as pd
import shapely as sh

from drift import *
from footprints import catalogue, records, strip_polys, near, project

T_WV=24+(4*3600+22*60+40)/86400


def sweep(radius=0,hours=1):
    photos=records().query('21 < day < 22').reset_index(drop=True)
    assert len(photos)==9
    c=catalogue('pan')
    strip=strip_polys(c)[1]
    target=project(sh.segmentize(strip,.001))
    # Include zero wind once, then 0.25% increments plus a 1.2% reference.
    settings=[(0,0)]+list(product(sorted([1.2]+[i/4 for i in range(1,13)]),[-20,-10,0,10,20]))
    offsets=[(0.,0.)] if radius==0 else [(r,a) for r in (radius/2,radius) for a in np.arange(0,360,22.5)]
    cfg=np.array([(*param,*off,clock) for param,off,clock in product(settings,offsets,[0,-4,4])])
    pct,angle,r,az,clk=cfg.T
    rows=[]
    for dep,shift in product((0,15),(.5,0.)):
        for item in photos.itertuples():
            xx,yy,_=WGS.fwd(np.full_like(az,item.lon),np.full_like(az,item.lat),az,r*1000)
            q=np.c_[xx,yy]
            data=dict(photo=item.photo,depth=dep,shift=shift,pct=pct,left=angle,
                      clock_h=clk,r_km=r,az=az)
            for model in ('glob','g12'):
                z=track(q,item.day+clk/24,T_WV,model,dep,pct,angle,shift=shift,hours=hours)
                assert np.isfinite(z).all()
                xy=project(sh.points(z))
                data[model+'_km']=(sh.distance(xy,target)-sh.distance(xy,target.boundary)*sh.contains(target,xy))/1000
                data[model+'_lon']=z[:,0]
                data[model+'_lat']=z[:,1]
            rows.append(pd.DataFrame(data))
    df=pd.concat(rows,ignore_index=True)
    df['worst_km']=df[['glob_km','g12_km']].max(axis=1)
    return df


def summarize(d):
    return (d.groupby('photo').agg(n=('worst_km','size'),
        min_glob_km=('glob_km','min'),min_g12_km=('g12_km','min'),
        min_worst_km=('worst_km','min'),inside_glob=('glob_km',lambda x:(x<=0).sum()),
        inside_g12=('g12_km',lambda x:(x<=0).sum()),inside_both=('worst_km',lambda x:(x<=0).sum()))
        .reset_index())


def run():
    summaries=[]
    opt=[]
    for radius in (0,10):
        d=sweep(radius)
        for label,df in [('noon_no_clock',d[(d.clock_h==0)&(d['shift']==.5)]),('all',d)]:
            a=summarize(df)
            a['offset_test_km']=radius
            a['cases']=label
            summaries.append(a)
            print(a.round(2).to_string(index=False),flush=True)
            for key in ['glob_km','g12_km','worst_km']:
                best=df.loc[df.groupby('photo')[key].idxmin()].copy()
                best['objective']=key
                best['cases']=label
                opt.append(best)
    s=pd.concat(summaries,ignore_index=True)
    p=pd.concat(opt,ignore_index=True)
    s.to_csv(R/'apr01.csv',index=False,float_format='%.5f')
    p.to_csv(R/'apr01_best.csv',index=False,float_format='%.7f')
    print('Most optimistic paired case')
    print(p.sort_values('worst_km').head(3).T)


if __name__=='__main__':
    run()
