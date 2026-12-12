"""How well do July endpoints and the measured shell profile constrain one another?"""
from pathlib import Path
from fleet import STORAGE,G,MODELS,export
import numpy as np
import pandas as pd
from lepas import isotope
from functools import lru_cache
from scipy.interpolate import interp1d
BANDS=['28to31','31to34','34to37','37to40']
def file(name,n=65536,year=2014,sub=4,centre=.5,seed=31003):
    return STORAGE/f'{year}-{name}-{n}-{seed}-{sub}-{centre}.npz'
def bands(b):
    return dict(zip(BANDS,np.bincount(b//6,minlength=4).tolist()))
def readnear(path,r=400):
    with np.load(path) as a:
        d=a['distance'];idx=a['idx'];t=a['T'];out=a['out']
        full=out[:,0]==0
        ok=full&(d<r)
        assert ok.sum()==ok[idx].sum()
        keep=ok[idx]&np.isfinite(t).all(axis=1)
        j=idx[keep]
        return dict(launched=len(out),survived=int(full.sum()),near400=ok.sum(),missing_temperature400=ok.sum()-keep.sum()),dict(
            endkm_all=d[ok],d=d[j],b=a['b'][j],T=t[keep].astype(float),p=out[j,7:],id=j,first=out[j,4],end=out[j,2:4],cross=a['cross'][j])
@lru_cache(maxsize=1)
def target():
    m,i=isotope()
    day=np.asarray(m['days2-25'],int)
    temp=np.asarray(m.temp,float)
    assert list(day[abs(temp-np.array(i.temp)[day])>.01])==[36,37]  # archive mismatch, see LEPAS.md
    return day,temp,np.array(i.temp)
def score(T,age=154):
    day,temp,daily=target()
    # Anchor by the nominal final date, interpolate in elapsed time, preserve precision.
    t=interp1d(np.arange(-193,1),T,axis=1)((np.arange(155)/154.-1)*age)
    e=t[:,day]-temp
    f=t-daily
    def rms(x):return np.sqrt((x*x).mean(1))
    return dict(knots=rms(e),shape=e.std(axis=1),daily=rms(f),daily_shape=f.std(axis=1),
                later=rms(e[:,day>=24]),early=rms(e[:,day<=15]),
                change=t[:,15]-t[:,0],smooth=t[:,14:17].mean(1)-t[:,:3].mean(1))
def run(prefix,settings,radii=(100,200,300)):
    rows=[];groups=[];best=[];counts=[]
    for name,n,year in settings:
        meta,z=readnear(file(name,n,year))
        print(name,year,meta,flush=True)
        for r in radii:
            sel=z['d']<r
            b=z['b'][sel]
            T=z['T'][sel]
            ix=z['id'][sel]
            p=z['p'][sel]
            base=dict(year=year,model=name,km=r)
            counts.append({**base,**meta,'total_in_radius':int((z['endkm_all']<r).sum()),'usable_in_radius':len(b),**bands(b)})
            if len(b)<20:continue
            for age in [115,154,193]:
                s=score(T,age)
                c=s.pop('change');sm=s.pop('smooth')
                k=dict(**base,age=age,n=len(b))
                rows.append({**k,**dict(zip(['min','p01','p05','median','p95'],np.round(np.percentile(c,[0,1,5,50,95]),5))),
                             **{f'drop{x}':int((c<=-x/10).sum()) for x in [20,25,30,35,38]},
                             'avg_drop3':int((sm<=-3).sum()),'avg_target':int((sm<=target()[2][14:17].mean()-target()[2][:3].mean()).sum())})
                if r!=200:continue
                for metric,v in s.items():
                    order=np.argsort(v)
                    for frac in [1,5,10]:
                        take=order[:int(np.ceil(len(b)*frac/100))]
                        groups.append({**k,'metric':metric,'top_pct':frac,'best':round(v[order[0]],5),
                                'cutoff':round(v[take[-1]],5),'all_median':round(np.median(v),5),'selected':len(take),
                                'drop3':int((c[take]<=-3).sum()),**bands(b[take])})
                    if metric in ('knots','daily','shape'):
                        j=order[0]
                        best.append({**k,'metric':metric,'launch_index':ix[j],'source_centre_S':28.25+.5*b[j],
                                     'min_score':round(v[j],5),'change':round(c[j],5),
                                     'first_day_lt200':int(z['first'][sel][j]),'Feb25_lon':round(float(p[j,0]),5),'Feb25_lat':round(float(p[j,1]),5)})
    for fn,x in [('cooling',rows),('ranking',groups),('best',best),('counts',counts)]:export(prefix+fn,x)
def convergence():
    rows=[]
    for name in ['nominal','left10','left20']:
        for sub,centre in [(4,.5),(8,.5),(2,.5),(4,0.)]:
            with np.load(file(name,8192,2014,sub,centre)) as f:
                end=f['out']
                ok=(end[:,0]==0)
                hit=ok&(f['distance']<200)
                ep=end[:,2:4].astype(float)
                if (sub,centre)==(4,.5):
                    reference=ep
                    valid=ok
                    arrived=hit
                both=valid&ok
                dif=G.inv(*reference[both].T,*ep[both].T)[2]/1000
                rows.append(dict(model=name,sub=sub,centre=centre,n=len(ok),complete=int(ok.sum()),inside200=int(hit.sum()),
                                 common_success=int((arrived&hit).sum()),common_complete=int(both.sum()),p50_km=round(np.median(dif),3),
                                 p90_km=round(np.percentile(dif,90),3),**bands(f['b'][hit])))
    export('convergence',rows)
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':
    import sys
    for which in sys.argv[1:] or ['main']:
        if which=='main':run('fleet_',[(name,65536,2014) for name in MODELS])
        elif which=='step':convergence()
        elif which=='years':run('other_',[(name,32768,year) for year in [2014,2012,2013,2016] for name in ['nominal','left10','left20']])
        else:raise ValueError(which)
