"""Separate the effects of a marginal endurance law and pairing it to speed.

Use the exact same approach samples for each comparison. Mutations below
are numerical controls, not alternative historical claims.
"""
import argparse
import numpy as np
from scipy.optimize import brentq
from pairflight import CAST,one,CASES
from arrive import draw
from olive_core import DRY_Q
from ranking import Chart
from gap import STEP,SHAPE,LO,HI,grid
from dependence import BASE

LABELS=('paired','permute_case','permute_all','replace_time','replace_both')
TARGETS=np.array([[88,-12],[-48,-20],[-48,-16],[14,22],[2,-14]])
WIDTHS=np.arange(6.,25.,1.)


def controls(r,n,chart):
    approach=73409+100*r
    data=draw(643+r,approach=approach)
    rng=np.random.default_rng(10417+r)
    earlier=data[3].copy()
    v=data[2].copy()
    t=rng.random(len(v))
    time=(np.interp(t,*np.array(DRY_Q).T)-20)*60-13
    speed=125+8*rng.standard_normal(len(v))
    for j,kind in enumerate(LABELS):
        result=data.copy()
        if j==1:
            # Every group has 24000 draws.
            for g in range(8):
                use=(result[5]==g)
                result[3,use]=rng.permutation(earlier[use])
        if j==2:result[3]=rng.permutation(earlier)
        if j>=3:result[3]=time
        if j==4:result[2]=speed
        out,m=one(result,CASES[0],60+r,chart)
        s,b,g,group,far,w,sym,slots=out.T
        z=w*BASE[slots.astype(int)]
        q=z*(1-.9*m)
        yield [np.average(g<62,weights=w),np.average(g<62,weights=z),np.average(g<62,weights=q),
               np.average(m,weights=z)*.9,*[np.average((abs(s-x)<10)&(abs(b-y)<10),weights=q) for x,y in TARGETS]]


def reweight(r,chart):
    # Read the recorded paired endpoints and recover the cross-track
    # standard normal by replaying with a retained draw index.
    from pairflight import simulate
    approach=73409+100*r
    data=draw(643+r,approach=approach)
    u=np.random.default_rng(60+r).normal(0,18,len(data[0]))
    a,_=simulate(data,seed=60+r,sigma=18)
    ok=(a[:,5]>0)&(a[:,4]<=87)
    with np.load(CAST/f'paired_{approach}.npz') as f:
        assert np.allclose(a[ok],f['positive'])
        mask=f['mask']
    a=a[ok]
    q=a[:,5]*BASE[a[:,7].astype(int)]*(1-.9*mask)
    return a[:,:2],u[ok],q


def spread(n,chart):
    raw=[reweight(r,chart) for r in range(n)]
    sb,x,w=[np.concatenate(v) for v in zip(*raw)]
    delta=sb-TARGETS[0]
    fixed=np.array([(abs(sb-c)<10).all(1) for c in TARGETS])
    ij=np.floor((sb-LO)/STEP).astype(int)
    ok=((ij>=0)&(ij<SHAPE)).all(1)
    key=ij[ok,0]*SHAPE[1]+ij[ok,1]
    def ratio(x,sd):
        return 18/sd*np.exp(.5*x*x*(1/18**2-1/sd**2))
    print('cross sd, ESS after silence & chart, best 20 s b %, gap / south / R297 south / east / inner')
    for sd in WIDTHS:
        z=w*ratio(x,sd)
        h=np.bincount(key,weights=z[ok],minlength=np.prod(SHAPE)).reshape(SHAPE)
        mass,c=grid(h[None,None],2.)
        m=mass[0,0]/z.sum()
        shares=[z[u].sum()/z.sum() for u in fixed]
        print(sd,round(z.sum()**2/(z@z)),*c[m.argmax()],round(100*m.max(),4),np.round(100*np.array(shares),4))
    # Solve on individual and pooled samples. Report multiple roots if any.
    for j in [1,2]:
        roots=[]
        for b,u,q in raw+[(sb,x,w)]:
            d=((abs(b-TARGETS[0])<10).all(1).astype(float)-(abs(b-TARGETS[j])<10).all(1))
            a=d!=0
            uu=u[a]; zz=q[a]*d[a]
            def diff(sd):return np.sum(zz*ratio(uu,sd))
            ys=[diff(x) for x in WIDTHS]
            roots.append([round(brentq(diff,l,l+1),4) for l,y,v in zip(WIDTHS,ys,ys[1:]) if y*v<0])
        print('roots vs',TARGETS[j],roots,'last is pooled')


def main(n):
    chart=Chart()
    a=[]
    for i in range(n):
        a.append(list(controls(i,n,chart)))
        print(i,flush=True)
    a=np.array(a)
    np.save(CAST/f'controls{n}.npy',a)
    for name,x in zip(LABELS,a.transpose(1,0,2)):
        print(name,'mean early without radio silence / with / with chart / sonar reach / G S S2 E I',
              (100*x.mean(0)).round(3),'sd pp',(100*x.std(0)).round(3))
    spread(n,chart)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--runs',type=int,default=12)
    main(p.parse_args().runs)
