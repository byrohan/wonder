"""Propagate uncertainty from numbered Fugro file records to field visibility.
Uniform sampling of feasible affine grids is a design, not a probability model.
"""
from . import precise
from .terrain_grid import D,R,gc,dem,geo
from .fields import layouts,simulate
from .regional import outcomes
from contacts import pos
from lines import points,envelope,nearest,encode
from scipy.stats import qmc
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,numpy as np,sys,time,json
C=D/'towplan';C.mkdir(exist_ok=True)
def draw(train,u,v,allowance):
    # Offset(n) = intercept + step * n. Area-weight by length of available
    # intercept interval, using equally spaced step midpoints every 0.01 m.
    steps=np.arange(160000,180000,dtype=float)/100+.005
    lower=np.max([r['offset']-r['distance']-allowance-r['number']*steps for r in train],axis=0)
    upper=np.min([r['offset']+r['distance']+allowance-r['number']*steps for r in train],axis=0)
    weight=np.maximum(0.,upper-lower)
    assert weight.sum()>0
    i=np.searchsorted(np.cumsum(weight),u*weight.sum(),side='right')
    s=steps[i];a=lower[i]+v*weight[i]
    for r in train:assert (np.abs(a+r['number']*s-r['offset'])<=r['distance']+allowance+1.e-6).all()
    return s,a

def validate():
    seeds=qmc.Sobol(d=2,scramble=True,seed=832).random_base2(14)
    info=[]
    for sign in [-1,1]:
        raw=points(sign)
        for eps in (150,300):
            for r in raw:
                b=[q for q in raw if q['id']!=r['id']]
                s,a=draw(b,*seeds.T,eps)
                dist=r['offset']-a-r['number']*s
                error=abs(dist)-r['distance']
                info.append(dict(sign=sign,control=r['id'],token=r['number'],range_m=r['distance'],
                    eps=eps,p05=np.percentile(dist,5),p50=np.median(dist),p95=np.percentile(dist,95),
                    err=abs(np.median(error)),within150=np.mean(abs(error)<=150),within300=np.mean(abs(error)<=300)))
    t=pd.DataFrame(info);t.to_csv(R/'tow_holdout.csv',float_format='%.6f',index=False)
    print(t[t.eps==150].round(1).to_string(index=False))
def plans(reps=(789,790),m=12):
    bases={}
    for rep in reps:
        rnd=qmc.Sobol(d=3,scramble=True,seed=112+rep).random_base2(m)
        # Affine plan, shifted case, and a more permissive constraint on both sources and path.
        for sign in [-1,1]:
            sources=points(sign)
            for shift in [0,150,300]:
                spacing,intercept=draw(sources,*rnd[:,:2].T,max(shift,150))
                for mode in ['box','wide'] if shift==150 else ['box']:
                    f=layouts(mode,m,rep=rep)
                    f[:,0]*=1./3.
                    f[:,1]=spacing
                    f[:,2]=-sign*intercept+(2*rnd[:,2]-1)*shift
                    f[:,3]*=spacing/1700.
                    bases[rep,sign,shift,mode]=f
    return bases
def experiment(fn,bed,rows,base,key):
    dest=C/(key+'.json')
    if dest.exists():return json.loads(dest.read_text())
    i,j=map(int,key[1:].split('-'))
    lon,lat=geo(i,j)
    q=pos((lon,lat))
    sign=1 if q>=0 else -1
    _,dx,dy,theta=rows[i,:4]
    raw=points(sign)
    env=envelope(raw,extra=150)
    ev=nearest(env,abs(q))
    z=bed[i-40:i+41,j-40:j+41].copy()
    out=[]
    for (rep,s,shift,mode),f in base.items():
        if s!=sign:continue
        v=f.copy();v[:,0]+=theta
        v[:,2]+=q
        ids=np.rint(sign*v[:,2]/v[:,1]).astype(int)
        dxs=v[:,2]-sign*ids*v[:,1]
        res=outcomes(simulate(fn,z,40,40,dx,dy,v))
        r=dict(key=key,rep=rep,lat=lat,lon=lon,offset=q,side='NW'if s>0 else'SE',
            possible=encode(ev),lo=int(ids.min()),hi=int(ids.max()),mode=mode,shift=shift,
            se05=np.percentile(dxs,5),se50=np.median(dxs),se95=np.percentile(dxs,95))
        r.update({a:int(b)for a,b in zip(['n','full','high','raised','cross','both','most'],res)})
        out.append(r)
    dest.write_text(json.dumps(out));return out
def main(partial=False,nt=2):
    validate()
    root=D if partial else R
    a=pd.read_csv(root/'short.csv')
    b=pd.read_csv(root/'thresholds.csv')
    keys=sorted(set(a[a.layer==1].key)|set(b[(b.layer==1)&b.screen].key)|{'V5109-06856','V4831-07939','V5448-06589','V6873-05420','V5805-05910','V5655-06163'})
    print('start',len(keys),flush=True)
    fn=precise.analytic();z=dem();rows=gc();base=plans()
    data=[]
    with ThreadPoolExecutor(max_workers=nt) as pool:
        for n,p in enumerate(pool.map(lambda k:experiment(fn,z,rows,base,k),keys)):
            data+=p
            if n%10==0:print('finished',n+1,flush=True)
    t=pd.DataFrame(data);t.to_csv(root/'tow_reps.csv',float_format='%.7f',index=False)
    agg={a:'sum' for a in ['n','full','high','raised','cross','both','most']}
    agg.update({a:'first' for a in ['lon','lat','offset','side','possible']})
    agg.update(lo='min',hi='max',se05='mean',se50='mean',se95='mean')
    t=t.groupby(['key','mode','shift']).agg(agg).reset_index()
    for name in ['full','high','raised','both','most']:t[name+'_pct']=t[name]/t.n*100
    # Conservative minimum of nominal, shifted, wide and raised cases.
    mat=t.groupby('key')[['full_pct','high_pct','raised_pct']].min()
    t['min_pct']=t.key.map(mat.min(axis=1))
    t['consider']=t.key.isin(set(b[b.screen].key)|set(a[a.screen].key))
    t.to_csv(root/'tow_plan.csv',float_format='%.7f',index=False)
    y=t[(t['mode']=='box')&(t['shift']==150)].sort_values('min_pct',ascending=False)
    print(y[['key','side','possible','lo','hi','se50','full_pct','high_pct','raised_pct','both_pct','min_pct','consider']].round(4).head(18).to_string(index=False))
if __name__=='__main__':main('--partial' in sys.argv)
