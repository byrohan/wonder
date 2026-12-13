"""Revisit the R304 three fixed windows, using ocean-weather hindcasts."""
import argparse,time
import numpy as np
from fine import bin_flights,AREAS
from sample import Archive
from hindcast import load,ROOT,INDEX,METHODS
from replay import records,ship_dist
from sea import ROT
from windage import offset

PICKS=[0,1,3]
RATES=[0,.01,.03]


def compute(d,kind,count,n,stride,step):
    outdir=ROOT/f'weighted_{kind}_{count}_{n}_{stride:g}_{step}'
    outdir.mkdir(exist_ok=True,parents=True)
    z=Archive()
    idx=d['idx']
    p=z.paths(idx,48)
    assert np.array_equal(z.t[idx],d['clock'])
    hpath=outdir/'flights.npy'
    if not hpath.exists():
        np.save(hpath,bin_flights(kind,count,stride,n)[PICKS])
    g=np.load(hpath)
    start=time.monotonic()
    values=np.zeros((len(idx),len(INDEX),len(RATES),2))
    for j,ii in enumerate(INDEX):
        center=d['target'][ii]
        assert np.allclose(center,list(AREAS.values())[PICKS[j]]@ROT)
        u=20*((np.arange(n)+.5)/n-.5)
        grid=center+np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)@ROT
        for k,rate in enumerate(RATES):
            cache=outdir/f'area{j}_rate{k}.npy'
            if cache.exists():
                values[:,j,k]=np.load(cache)
                continue
            part=values[:,j,k]
            for i,mass in enumerate(g[j]):
                loc=np.flatnonzero(mass>0.)
                if not len(loc):continue
                delay=i*stride
                path,edge=offset(p,center,rate,delay=delay)
                assert edge==0.
                pieces=records(delay,48)
                pieces=pieces[pieces[:,7]<7].copy()
                for lo in range(0,len(path),192):
                    a=ship_dist(path[lo:lo+192],grid[loc],pieces,7.)
                    for t,slot in enumerate([2,4]):
                        hit=a[:,0,:slot].min(1)<=49
                        part[lo:lo+len(a),t]+=np.einsum('ij,j->i',hit,mass[loc])
            np.save(cache,part)
            print('area',j,'rate',rate,'s',round(time.monotonic()-start,1),flush=True)
    return values,g.sum((1,2))


def show(d,x,mass,step):
    with np.load(ROOT/f'cv_{step}_20_id_1.npz') as f:
        w=f['w'][INDEX]
    yrs=d['years']
    print('masses %',100*mass)
    for k,method in enumerate(METHODS):
        def reach(select):
            wt=w[:,k,select]
            return np.einsum('ij,jikl->ikl',wt/wt.sum(1)[:,None],x[select])
        y=reach(np.ones(len(yrs),bool))
        drop=np.stack([reach(yrs!=v) for v in np.unique(yrs)])
        print('method',method,'fractions NW east south by wind & 24h,48h percent',
              np.round(100*y/mass[:,None,None],4).tolist())
        for i,j in ((1,0),(0,2)):
            for rate in range(len(RATES)):
                for t in [0,1]:
                    def q(a):
                        diff=a[...,i,rate,t]-a[...,j,rate,t]
                        return np.divide(mass[i]-mass[j],diff,out=np.full_like(diff,np.inf),where=abs(diff)>1.e-14)
                    if not 0<=q(y)<=1:continue
                    r=q(drop)
                    print('crossing',i,'to',j,'rate',RATES[rate],'h',(t+1)*24,round(float(q(y)),4),
                          'drop',np.round([min(r),max(r)],4),'feasible',sum((r>=0)&(r<=1)))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--step',type=int,choices=[6,24],default=6)
    p.add_argument('--side',type=int,default=20)
    p.add_argument('--stride',type=float,default=.5)
    p.add_argument('--kind',default='olive')
    p.add_argument('--count',type=int,default=256)
    a=p.parse_args()
    d=load(a.step)
    x,m=compute(d,a.kind,a.count,a.side,a.stride,a.step)
    show(d,x,m,a.step)
