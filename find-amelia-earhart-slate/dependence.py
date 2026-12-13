"""What if missing several expected radio slots has a common cause?"""
from math import comb
from pathlib import Path
import argparse
import numpy as np
from scipy.special import poch
from ranking import Chart,ROT,tiles,coords,SIZE
from repeat import RUNS,FIRST,N

K=np.arange(7)
N45=(K+1)//2
N15=K//2
BASE=.64**N45*.28**N15


def integrate(n,a,b,listen=.9):
    # Exact E[(1 - listen * p)^n], p ~ Beta(a,b).
    return np.array([sum(comb(m,j)*(-listen)**j*poch(a,j)/poch(a+b,j)
                    for j in range(m+1)) for m in n])


def likelihoods():
    lo=np.maximum(0,1-.36*N45-.72*N15)
    hi=np.where(K>=2,.28,np.where(K==1,.64,1))
    # The same U(0,1) gate for every slot gives the largest possible
    # probability of continued silence, preserving the marginal rates.
    out={'independent':BASE,'beta':integrate(N45,2,3)*integrate(N15,4,1),
         'half_attempts':.82**N45*.64**N15,
         'fixed_marginal_low':lo,'fixed_marginal_high':hi}
    for f in (.01,.05,.10,.20,.25,.50,1.):
        out[f'outage_{f:g}']=f+(1-f)*BASE
    return out


def build(n):
    chart=Chart()
    # Navigation x missed slots x time before 21:15 x chart class x square
    sums=np.zeros((4,7,2,2,SIZE))
    for seed in range(FIRST,FIRST+n):
        x,y,w,t,k,b,nav=np.load(RUNS/f'{seed}.npy').T
        j=tiles(np.c_[x,y]@ROT.T)
        m=chart.mask(x,y)
        np.add.at(sums,(nav.astype(int),k.astype(int),(t<21.25).astype(int),m.astype(int),j),w)
    np.savez_compressed(RUNS/f'aggregate{n}.npz',stats=sums)
    return sums


def summary(sums):
    # Equal original sample per navigation case, then condition jointly.
    stone=sums.sum(0)
    earlytotal=stone.sum((2,3))
    raw=earlytotal.sum(1)
    post=stone[:,: ,0]+.1*stone[:,:,1]
    idx=tiles(np.array([[85,-15],[-45,-15],[5,15],[5,25],[75,-25]]))
    print('Number of silent slots 0 to 6. Weight before silence and chart')
    print(np.round(raw/raw.sum(),5))
    print('Model, early % before sonar, detected %, early % after null, A / south / near east / east / B %, peak (s,b)')
    for name,p in likelihoods().items():
        denom=raw@p
        early=earlytotal[:,1]@p/denom
        rate=.9*(stone[:,:,1].sum((1,2))@p)/denom
        mass=np.einsum('i,ijk->jk',p,post)
        assert abs(mass.sum()/denom-1+rate)<1.e-7
        m=mass.sum(0)/mass.sum()
        print(name,*np.round(100*np.r_[early,rate,mass[1].sum()/mass.sum(),m[idx]],3),coords(m.argmax()))
    print('Switch points in f for f + (1-f) * independent likelihood, prior to normalization')
    def root(a):
        x=a@BASE
        y=a.sum()
        if x*y>0:return None
        return x/(x-y)
    print('half by 21:15, pre and post chart',root(earlytotal[:,1]-.5*raw),
          root((post[:,1]-post[:,0]).sum(1)))
    q=post.sum(1)
    print('A equals south',root(q[:,idx[0]]-q[:,idx[1]]))
    print('A equals published east',root(q[:,idx[0]]-q[:,idx[3]]))
    print('Navigation subgroup, independent and high dependence before-sonar early shares, relative initial share after all filters')
    for li in [BASE,likelihoods()['fixed_marginal_high']]:
        x=sums.sum((3,4))
        y=np.einsum('i,qij->qj',li,x)
        z=np.einsum('i,qij->qj',li,sums[:,:,:,0].sum(3)+.1*sums[:,:,:,1].sum(3))
        print('early',np.round(100*y[:,1]/y.sum(1),2),'mix',np.round(100*z.sum(1)/z.sum(),2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=N)
    summary(build(p.parse_args().count))
