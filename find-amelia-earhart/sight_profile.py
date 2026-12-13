"""Aggregate the sighting intervals by minute without rounding their endpoints."""
import argparse
from pathlib import Path
import numpy as np
from sight_window import POINT,AXES,MOVE,interval,block,Winds,NAMES

EDGES=np.arange(-15.,16.)
OUT=Path('out/encounter')


class Collector:
    def __init__(self):
        self.saved=[]

    def __call__(self,t,t1,a,p,h):
        r0=(POINT-a[:,None])*AXES+(t-10.5)*MOVE
        r1=(POINT-p[:,None])*AXES+(t1-10.5)*MOVE
        lo,hi=interval(*np.moveaxis(r0,-1,0),*np.moveaxis(r1-r0,-1,0),
                       h[:,0,None],h[:,1,None])
        for j in range(2):
            idx=np.flatnonzero(hi[:,j]>lo[:,j])
            start=np.maximum(-15.,60*((t-10.5)+lo[idx,j]*(t1-t)))
            end=np.minimum(15.,60*((t-10.5)+hi[idx,j]*(t1-t)))
            inside=start<end
            self.saved.append((j,idx[inside],start[inside],end[inside]))


def profile(met,n,dt,aim,accel,seed=70002):
    val=np.zeros((2,3,len(EDGES)-1))
    for i in range(19):
        sink=Collector()
        out,_,_,instant,change=block(5.5+.1*i,n,aim,'updated',met,seed+i,dt,accel,sink)
        for j,idx,left,right in sink.saved:
            if not len(idx):
                continue
            minutes=np.maximum(0,np.minimum(right[:,None],EDGES[1:])-np.maximum(left[:,None],EDGES[:-1]))
            line=out[idx,2]
            val[j,0]+=minutes.sum(axis=0)
            val[j,1]+=minutes[line<=19.3].sum(axis=0)
            val[j,2]+=minutes[(line>=18.7)&(line<=19.3)].sum(axis=0)
    return val


def report(totals,n,dt):
    for (a,k),q in totals.items():
        other=OUT/f'window-{a}-{n}-{dt}-{int(k)}.npz'
        if other.is_file():
            with np.load(other) as z:
                line=z['out'][:,2]
                keep=(line>=18.7)&(line<=19.3)
                duration=z['duration'][keep]
                np.testing.assert_allclose(q[:,2].sum(axis=1),duration[:,:,4].sum(axis=0),atol=1.e-7)
                np.testing.assert_allclose(q[:,2,:15].sum(axis=1),duration[:,:,0].sum(axis=0),atol=1.e-7)
        print(a,'variable airspeed' if k else 'steady','for 1842–1918 both vessels, by 5-min bin and at 5,10,15 min lag allowance')
        for j,name in enumerate(NAMES):
            v=q[j,2]
            print(name,np.round(v.reshape(6,5).mean(axis=1),1),
                  np.round([v[15-i:15].mean() for i in [5,10,15]],1))
        if a==90 and not k:
            print('Ontario and steamer in each minute to 1030',np.round(q[:,2,:15],2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=2000)
    p.add_argument('--dt',type=float,default=.1,choices=(.1,.05,.025))
    p.add_argument('--read',action='store_true')
    cfg=p.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    r={}
    met=None if cfg.read else Winds()
    for a in [60,90]:
        for k in [0,1]:
            path=OUT/f'profile-{a}-{cfg.n}-{cfg.dt}-{k}.npy'
            if cfg.read:
                r[a,k]=np.load(path)
            else:
                r[a,k]=profile(met,cfg.n,cfg.dt,a,k)
                np.save(path,r[a,k])
            print(a,k,'done',flush=True)
    report(r,cfg.n,cfg.dt)
