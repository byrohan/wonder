"""Historical wind sensitivities for the three chart gaps in R35."""
from dataclasses import replace
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import cumulative_trapezoid
from search_weather import (at, SEC, SAMPLE, CARRIER, SITES, END,
                            DURATION, definition, observed, interp)
from drifters import Region
from analogue import shares
from tracks import unit

COEF=(0,.01,.02,.03,.04,.05)
SOURCES=('20CR','LEX','group','nearest','LEXbias','fixed300')


def histories(site,ts):
    """Co-located model error is applied to the gap only in the LEXbias scenario."""
    loc=SITES[site]
    baseline=at(SEC+ts*3600,loc)
    obs=[]
    distance=[]
    for ship in CARRIER:
        t,wind,xy=observed(ship)
        assert ts[0]>=t[0] and ts[-1]<=t[-1]
        obs.append(interp(ts,t,wind))
        distance.append(np.linalg.norm(interp(ts,t,xy)-loc,axis=1))
        if ship=='LEX':
            wx=at(SEC+t*3600,xy)
            adjusted=baseline+interp(ts,t,wind-wx)
    obs=np.stack(obs,axis=1)
    d=np.stack(distance,axis=1)
    nearest=obs[np.arange(len(d)),np.argmin(d,axis=1)]
    return {'20CR':baseline,'LEX':obs[:,0],'group':obs.mean(axis=1),
            'nearest':nearest,'LEXbias':adjusted,'fixed300':np.tile(15*unit(300),(len(ts),1))}


def winds(site,step=1/12):
    # All 6 h positions are maintained, including the first point bracketing the end.
    a=definition(site)[1]
    n=int(np.ceil(DURATION[site]/6.))
    times=a+np.arange(n+1)*6
    ts=np.linspace(times[0],times[-1],int(round(n*6/step))+1)
    curves=histories(site,ts)
    result={}
    for k,y in curves.items():
        integ=cumulative_trapezoid(y,ts,axis=0,initial=0)
        result[k]=interp(times,ts,integ)
    np.testing.assert_allclose(result['fixed300'],(times-a)[:,None]*unit(300)*15,atol=1e-8)
    return result


def trajectory(site,x,method,inc,c):
    assert x.delta.shape==inc.shape
    q=replace(x,delta=x.delta+c*inc)
    area=shares(site,q)[1]
    if method=='fixed300':
        straight=shares(site,x,15*c*unit(300))[1]
        assert abs(straight-area)<1.e-6
    return area


def run():
    root=Region()
    Path('out').mkdir(exist_ok=True)
    with open('out/lee.csv','w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['site','uid','year','source','pct_wind','mid','dx','dy'])
        for site in SAMPLE:
            z=[w for w in root.select(site) if w.drogue==1 and not w.reason]
            inc=winds(site)
            fine=winds(site,1/60)
            print(site,'n',len(z),'max 5% difference on finer time grid, NM',
                  round(max(np.max(np.linalg.norm(inc[k]-fine[k],axis=1)) for k in SOURCES)*.05,4))
            print('source, terminal extra 2% displacement, count reaching ≥90%, median, at 0–5%')
            for k in SOURCES:
                data=[]
                for c in COEF:
                    drift=c*interp(DURATION[site],np.arange(len(inc[k]))*6.,inc[k])
                    if c==.02:
                        show=drift
                    values=[]
                    for x in z:
                        a=trajectory(site,x,k,inc[k],c)
                        wr.writerow([site,x.uid,x.year,k,round(c*100),a,*drift])
                        values.append(a)
                    data.append(values)
                v=np.asarray(data)
                print(k,np.round(show,1).tolist(),(v>=90).sum(axis=1).tolist(),
                      np.round(np.median(v,axis=1),1).tolist(),flush=True)
                if k=='20CR':
                    v0=v
                else:
                    assert np.allclose(v[0],v0[0])
                    print('  vs 20CR gains/losses',
                          ((v>=90)&(v0<90)).sum(axis=1).tolist(),
                          ((v<90)&(v0>=90)).sum(axis=1).tolist())


if __name__=='__main__':
    run()
