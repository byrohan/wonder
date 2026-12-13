"""Couple Rose's compact paired fuel flights to R284's observation model.

The R252–254 segment construction is adapted, with continuous closest
approach and an optional glare asymmetry. No historical identification
or survey-grade search coverage is implied.
"""
import argparse
import numpy as np
from arrive import draw,prepare
from ranking import Chart
from dependence import BASE
from gap import Surfaces,ROT
from repeat import ROOT

CAST=ROOT/'paired'
# Same nominal versus high and low consumption and two line scatters.
CASES=[('paired',1.,18,'corrected'),('narrow',1.,10,'corrected'),
       ('high',1.08,18,'corrected'),('low',.92,18,'corrected'),
       ('partial',1.,18,'partial'),('heading',1.,18,'heading'),
       ('forecast',1.,18,'forecast'),('noon',1.,18,'noon')]


def closest(z,step,target):
    a=z-target
    phase=(-(a*step.conj()).real/(abs(step)**2+1e-14)).clip(0,1)
    near=a+phase*step
    return abs(near),near.imag


def simulate(data,seed=60,sigma=18,drift='corrected'):
    rng=np.random.default_rng(seed)
    t,s,v,g,b,group=data
    n=len(g)
    z=s+1j*(b+rng.normal(0,sigma,n))
    mean=rng.uniform(15,45,n)
    q=rng.choice([-1,1],n)
    noise=rng.normal(0,4,n)
    along=4.47
    if drift=='corrected':d=noise
    elif drift=='partial':
        from scipy.special import ndtr
        d=-13.855*ndtr(noise/4)
    elif drift=='heading':d=np.full(n,-13.855)
    elif drift=='forecast':d=6.145+noise*3.54/4
    elif drift=='noon':
        # R285: illustrative later low-level wind from ESE at 15 kt
        # corrected using an assumed ENE 15 kt. Preserve speed along s.
        along=10.70
        d=15.-10.51+noise
    else:raise ValueError(drift)
    inbound=1.92*np.exp(1.763j)
    earlier=z-(t-1095)*inbound
    baker=-36.88-6.57j
    how,side=closest(earlier,z-earlier,0.)
    bak,_=closest(earlier,z-earlier,baker)
    stop=1213+g
    ranges=np.array([abs(z-inbound*(t-k).clip(0)) for k in [1152,1168,1213]])
    for i in range(80):
        dur=np.clip(stop-t,0,rng.gamma(4,mean/4))
        vel=(q*v+along+1j*d)/60
        for j,k in enumerate([1152,1168,1213]):
            use=(k>=t)&(k<=t+dur)
            ranges[j,use]=abs(z[use]+(k-t[use])*vel[use])
        step=dur*vel
        a,bnew=closest(z,step,0.)
        side=np.where(a<how,bnew,side)
        how=np.minimum(how,a)
        bak=np.minimum(bak,closest(z,step,baker)[0])
        z=z+step
        t=t+dur
        q=-q
        if np.all(t>=stop-1.e-7):break
    assert np.all(t>=stop-1.e-7)
    ok=(g>=0)&(ranges.max(0)<=abs(earlier))
    # Keep these diagnostics for comparison with the R252 public snippet.
    rawdiag=np.array([ok.mean(),(z.real[ok]>0).mean(),np.median(abs(z[ok]))])
    reach=np.where(side>0,20.,8.)
    visible=np.clip((reach-how)/(reach*2/3),0.,1.)
    symmetric=np.clip((15.-how)/10.,0.,1.)
    wt=ok*(1-.6*np.clip((10.-bak)/7.,0.,1.))
    slots=(g[:,None]>np.arange(32,183,30)).sum(1)
    return np.c_[z.real,z.imag,g,group,ranges.max(0),wt*(1-.9*visible),wt*(1-.9*symmetric),slots],rawdiag


def one(data,case,rseed,chart):
    name,rate,sigma,drift=case
    result,diag=simulate(data,rseed,sigma,drift)
    x,y,g,group,far,w,sym,slots=result.T
    xy=result[:,:2]@ROT
    mask=chart.mask(*xy.T)
    if name=='narrow' and rseed==60:
        print('R252 reference',diag,'chart overlap using exact marks',np.average(mask,weights=sym))
    keep=(w>0)&(far<=87)
    return result[keep],mask[keep]


def build(n=8,begin=73409):
    CAST.mkdir(parents=True,exist_ok=True)
    chart=Chart()
    for i in range(n):
        approach=begin+100*i
        # Keep the same approach and airborne samples for comparisons.
        prepare(approach)
        for rate in (1.,1.08,.92):
            data=draw(643+i,approach=approach,rate=rate)
            for case in CASES:
                name,c,_,_=case
                if c!=rate:continue
                path=CAST/f'{name}_{approach}.npz'
                if path.exists():continue
                result,mask=one(data,case,60+i,chart)
                temp=path.with_suffix('.part.npz')
                np.savez_compressed(temp,positive=result,mask=mask)
                temp.replace(path)
                print('saved',path,result.shape,flush=True)


def aggregate(name,n=8,begin=73409):
    z=Surfaces(8)
    diag=[]
    for i in range(n):
        approach=begin+100*i
        with np.load(CAST/f'{name}_{approach}.npz') as f:
            a=f['positive']; mask=f['mask']
        x,y,g,group,far,w,sym,slots=a.T
        wt=w*BASE[slots.astype(int)]
        z.add(a[:,:2],wt,mask,group)
        ww=wt*(1-.9*mask)
        hit=(abs(x-88)<10)&(abs(y+12)<10)
        diag.append([np.average(g<62,weights=wt),np.average(mask,weights=wt)*.9,np.average(hit,weights=ww),
                     np.average(g==259,weights=wt)])
    z.save(CAST/f'{name}_gap{n}.npz')
    return z,np.array(diag)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--runs',type=int,default=8)
    cfg=p.parse_args()
    build(cfg.runs)
    for name,*_ in CASES:
        a,d=aggregate(name,cfg.runs)
        print(name,'mean % early, sonar, 20 NM gap, censored',np.round(100*d.mean(0),3),
              'SD pp',np.round(100*d.std(0),3))
