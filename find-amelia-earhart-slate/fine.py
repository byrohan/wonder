"""Independent time resolution and buoy deletion tests of the two-day contrasts."""
import argparse,time
import numpy as np
from exposure import ROOT
from forty import sample,table40
from sample import Archive,by_group
from windage import offset
from replay import records,ship_dist
from released import flights
from sea import ROT

AREAS={'G':(88,-12),'E':(14,22),'Eshift':(16,22),'S':(-48,-20),'Sshift':(-47,-20)}


def bin_flights(kind,n,stride,nt):
    # Allocate a separate, uniformly spaced grid in each 20 NM square.
    a=np.zeros((len(AREAS),int(7/stride)+1,nt*nt))
    total=0.
    for sb,t,w in flights(kind,n):
        total+=w.sum()
        for j,center in enumerate(AREAS.values()):
            use=(abs(sb-center)<10).all(1)
            x,y=np.floor((sb[use]-center+10)*nt/20).astype(int).T
            k=x+y*nt
            u=t[use]/stride
            i=np.floor(u).astype(int)
            np.add.at(a[j],(i,k),w[use]*(i+1-u))
            np.add.at(a[j],(i+1,k),w[use]*(u-i))
    return a/total


def run(count,nt,stride):
    t0=time.perf_counter()
    root=ROOT/f'fine_{count}_{nt}_{stride:g}'
    root.mkdir(exist_ok=True,parents=True)
    z=Archive()
    ix,_=sample(z,table40()[0]@ROT)
    p=z.paths(ix,48)
    g=bin_flights('olive',count,stride,nt)
    print('masses %',100*g.sum((1,2)),flush=True)
    for j,center in enumerate(AREAS.values()):
        path=root/f'band{j}.npz'
        if path.exists():continue
        c=center@ROT
        u=20*((np.arange(nt)+.5)/nt-.5)
        grid=c+np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)@ROT
        out=np.zeros((len(ix),3,2))
        for q,r in enumerate([0,.01,.03]):
            for i,impulse in enumerate(g[j]):
                if not impulse.any():continue
                delay=i*stride
                v,_=offset(p,c,r,delay=delay)
                pieces=records(delay,48)
                pieces=pieces[pieces[:,7]<7].copy()
                for lo in range(0,len(v),80):
                    a=ship_dist(v[lo:lo+80],grid,pieces,7.)
                    for k,slot in enumerate([2,4]):
                        hit=a[:,0,:slot].min(1)<=49
                        out[lo:lo+len(a),q,k]+=np.einsum('ij,j->i',hit,impulse)
            print('area',j,'wind',r,'sec',round(time.perf_counter()-t0,1),flush=True)
        np.savez_compressed(path,out=out,global_mass=g[j].sum())
    total=g.sum((1,2))
    values=np.stack([np.load(root/f'band{j}.npz')['out'] for j in range(len(g))],axis=-1)
    ids=z.ids[ix]
    years=z.year[ix]
    early=by_group(values,ids).mean(0)
    drops=np.array([by_group(values[years!=y],ids[years!=y]).mean(0) for y in np.unique(years)])
    print('Within area %',list(AREAS))
    for i in range(3):
        print('wind index',i, np.round(100*early[i]/total,4).tolist())
    for a,b in [(0,1),(0,2),(0,3),(0,4)]:
        x=(total[a]-total[b])
        p=x/(early[...,a]-early[...,b])
        q=x/(drops[...,a]-drops[...,b])
        print('G vs',list(AREAS)[b],'q by wind rows, 24/48 columns',np.round(p,4).tolist(),
              'min/max drop one year',np.round([np.min(q,axis=0),np.max(q,axis=0)],4).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=256)
    p.add_argument('--side',type=int,default=40)
    p.add_argument('--step',type=float,default=.25)
    a=p.parse_args()
    assert 7/a.step==int(7/a.step)
    run(a.count,a.side,a.step)
