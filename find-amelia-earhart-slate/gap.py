"""How often does the R283 gap coincide with the leading 20 NM window?

Accumulate raw weights tagged by navigation group and the printed chart
mask. Scan on a 2 NM lattice and then refine to a 0.5 NM lattice. Both
use exact endpoint membership at that stride.
"""
import argparse
from pathlib import Path
import numpy as np
from dependence import BASE
from ranking import Chart,ROT,RUNS,FIRST,N
from sea import H,geo

GAP=np.array([88.,-12.])
OTHER=np.array([2.,-14.])
LO=np.array([-180.,-120.])
HI=np.array([200.,120.])
STEP=.5
WIDTH=20
LENGTH=int(WIDTH/STEP)
SHAPE=tuple(((HI-LO)/STEP).astype(int))


class Surfaces:
    def __init__(self,n):
        self.hist=np.zeros((n,2,*SHAPE),float)
        self.total=np.zeros((n,2))
        self.disc=np.zeros((n,2))
        self.disc_wgs=np.zeros((n,2))

    def add(self,sb,weights,gray,group):
        gi=(group.astype(int),gray.astype(int))
        np.add.at(self.total,gi,weights)
        k=np.floor((sb-LO)/STEP).astype(int)
        ok=((k>=0)&(k<SHAPE)).all(1)
        np.add.at(self.hist,(gi[0][ok],gi[1][ok],k[ok,0],k[ok,1]),weights[ok])
        close=(np.abs(sb-GAP)<10).all(1)
        if np.any(close):
            dist=np.sum((sb[close]-GAP)**2,axis=1)<64
            local=geo(H+(sb[close]@ROT)/60,True)@ROT.T
            dist_wgs=np.sum((local-GAP)**2,axis=1)<64
            idx=tuple(a[close] for a in gi)
            np.add.at(self.disc,idx,weights[close]*dist)
            np.add.at(self.disc_wgs,idx,weights[close]*dist_wgs)

    def save(self,path):
        np.savez_compressed(path,counts=self.hist,total=self.total,disc=self.disc,wgs=self.disc_wgs)

    @classmethod
    def read(cls,path):
        with np.load(path) as f:
            obj=cls(0)
            obj.hist=f['counts']
            obj.total=f['total']
            obj.disc=f['disc']
            obj.disc_wgs=f['wgs']
        return obj


def build(n):
    chart=Chart()
    z=Surfaces(4)
    for seed in range(FIRST,FIRST+n):
        x,y,w,t,k,b,nav=np.load(RUNS/f'{seed}.npy').T
        z.add(np.c_[x,y]@ROT.T,w*BASE[k.astype(int)],chart.mask(x,y),nav)
    z.save(RUNS/f'gap{n}.npz')
    return z


def grid(a,stride):
    skip=int(stride/STEP)
    assert stride==skip*STEP
    cum=np.pad(a.cumsum(-1).cumsum(-2),((0,0),(0,0),(1,0),(1,0)))
    h=LENGTH
    p=cum[:,:,h::skip,h::skip]-cum[:,:,h::skip,:-h:skip]-cum[:,:,:-h:skip,h::skip]+cum[:,:,:-h:skip,:-h:skip]
    u,v=np.meshgrid(*(np.arange(lo+10,hi-10+.01,stride) for lo,hi in zip(LO,HI)),indexing='ij')
    return p.reshape(*p.shape[:2],-1),np.c_[u.ravel(),v.ravel()]


def analyze(z,stride=2.,detail=True):
    hist,centers=grid(z.hist,stride)
    nr=len(hist)
    dist=np.linalg.norm(centers-GAP,axis=1)
    gi=np.flatnonzero(dist==0)[0]
    oi=np.flatnonzero((centers==OTHER).all(1))[0]
    print('Scan stride',stride,'NM, groups',nr,'sum weights',round(z.total.sum(),2))
    for how in ['joint','equal']:
        answers=[]
        for d in (np.arange(101)/100 if stride==2 else [0,.5,.9,1]):
            denom=z.total@np.array([1.,1.-d])
            if how=='joint':denom=np.full(nr,denom.mean())
            scale=np.column_stack([1/denom,(1-d)/denom])/nr
            mass=np.einsum('ij,ijk->k',scale,hist)
            win=mass.argmax()
            # A square centred beyond the scanned lattice can extend into
            # the scanned domain. Bound its mass by the entire border band.
            width=LENGTH
            inside=z.hist[:,:,width:-width,width:-width].sum((2,3))
            bound=np.sum((z.total-inside)*scale)
            hit=mass[win]
            if stride==2:answers.append((int(round(d*100)),dist[win]<=8,dist[win],hit,bound))
            if np.min(abs(np.array([0,.45,.5,.9,1])-d))<.0001:
                print(how,'p',d,'best',centers[win],'%',
                      round(100*hit,4),'G %, rank',round(100*mass[gi],4),np.sum(mass>mass[gi])+1,
                      'other %',round(100*mass[oi],4),
                      'circle flat/wgs %',np.round([np.sum(q*scale)*100 for q in [z.disc,z.disc_wgs]],4),
                      'border bound %',round(bound*100,4))
                if detail and d==.9:
                    q=mass.copy()
                    tops=[]
                    for _ in range(6):
                        j=q.argmax()
                        tops.append((*map(int,centers[j]),float(round(100*q[j],4))))
                        q[(np.abs(centers-centers[j])<20).all(1)]=-1
                    print('disjoint greedy peaks s,b,%',tops)
                    print('groupwise peaks',[(tuple(map(float,centers[r.argmax()])),round(float(r.max()*100),3),
                                              round(float(r[gi]*100),3)) for r in
                                             np.einsum('ij,ijk->ik',np.tile([1.,1-d],(nr,1)),hist)/(z.total@np.array([1.,1-d]))[:,None]])
        if answers:
            print('p percent where leader is within 8 NM of gap:',[i for i,yes,*_ in answers if yes])
            print('largest total border bound / best',round(max(r[-1]/r[-2] for r in answers),3))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=N)
    p.add_argument('--cached',action='store_true')
    a=p.parse_args()
    z=Surfaces.read(RUNS/f'gap{a.count}.npz') if a.cached else build(a.count)
    analyze(z)
    analyze(z,.5,False)
