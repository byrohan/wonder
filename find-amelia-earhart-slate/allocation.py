"""How much could even a fragmented search cover at 2 NM resolution?

Fit on one block of primary flights. Check the plan on a disjoint block.
Fractional cells provide an optimistic upper limit for a fixed area or a
lower limit on the area for a fixed mass. A second calculation enforces
the same-area square geometry familiar from the earlier analyses.
"""
from collections import defaultdict
from scipy.optimize import linprog
from scipy.ndimage import label
import numpy as np
import argparse,csv
from altitude import ROOT,KEYS,MODES,LO
from skyreport import sweep,peak,coordinates
from coverage import active,cut,check

SET={'old':['old'],'local':['paired'],'core':['old','paired'],'mix':['old','half','paired','ship','wide','near'],
     'stress':MODES,'without':['old','paired'],'either':['old','paired']}
DX=2
AREA=DX**2
FACTOR=1.e5


def groups(a,b,name):
    z0=[0,1] if name=='either' else [1] if name=='without' else [0]
    ix=[(i,MODES.index(w),q) for q in z0 for w in SET[name] for i in range(len(KEYS))]
    stats=[f'{KEYS[i]}_{MODES[j]}_{q}' for i,j,q in ix]
    return stats,np.stack([a[i,j,q] for i,j,q in ix]),np.stack([b[i,j,q] for i,j,q in ix])


def read(start,count):
    m=None
    for i in range(start,start+count):
        with np.load(ROOT/f'n20000/{i}.npz') as f:
            assert f['keys'].tolist()==KEYS and f['modes'].tolist()==MODES
            a=f['maps'].astype(float)
            if m is None:m=a/count
            else:m+=a/count
    return m


def fractional(A,area=None,target=None):
    assert (area is None)!=(target is None)
    k=A.shape[0]
    q=A.reshape(k,-1)
    use=q.max(0)>0
    m=q[:,use]*FACTOR
    n=m.shape[1]
    if area is not None:
        # Optimize the least raw mass. Normalize scores to avoid
        # infeasibilities from tiny per-cell weights in percent units.
        r=linprog(np.r_[np.zeros(n),-1.],A_ub=np.vstack((np.c_[-m,np.ones(k)],np.r_[np.ones(n),0.])),
                b_ub=np.r_[np.zeros(k),area/AREA],bounds=[(0.,1.)]*n+[(0.,None)],method='highs')
        assert r.success,r.message
        z=r.x[:-1]
        # Verify the upper bound independently from the weighted density.
        weights=np.maximum(-r.ineqlin.marginals[:k],0.)
        weights/=weights.sum()
        scores=np.sort(weights@m)[::-1]
        assert area%AREA==0
        dual=scores[:area//AREA].sum()
        optimum=(m@z).min()
        assert abs(dual-optimum)<1.e-4 and abs(optimum+r.fun)<1.e-4
        assert z.sum()<=area/AREA+1.e-5
    else:
        r=linprog(np.ones(n),A_ub=-m,b_ub=-np.ones(k)*target*FACTOR,bounds=(0.,1.),method='highs')
        assert r.success,r.message
        z=r.x
        assert (m@z).min()>=target*FACTOR-1.e-4
        weights=np.maximum(-r.ineqlin.marginals,0.)
        dual=target*FACTOR*weights.sum()-np.maximum(weights@m-1.,0.).sum()
        assert abs(dual-z.sum())<1.e-4
    portion=np.zeros(len(use));portion[use]=z
    portion=portion.reshape(A.shape[1:])
    return portion.clip(0.,1.)


def fragmented(a,b,name):
    def assess(p):return np.sum(p,axis=(1,2)).min()
    # Rounded fixed-area solutions keep the largest fractions.
    # Rounded fixed-mass solutions include all fractional cells.
    rows=[]
    for area,target in [(q,None) for q in [100,400,800,1200,2000,5000]]+[(None,x) for x in [.1,.25,.5,.75,.9]]:
        if target is not None and np.min(a.sum((1,2)))<target:continue
        v=fractional(a,area,target)
        if area is not None:
            pick=np.zeros(v.shape,bool)
            pick.ravel()[np.argsort(-v.ravel(),kind='stable')[:area//AREA]]=True
        else:pick=v>1.e-9
        n=label(pick)[1]
        mass=assess(v*a)
        total=pick.sum()*AREA
        tr=assess(pick*a);te=assess(pick*b)
        # Best individual model if unconstrained by the other models.
        if area is not None:
            best=np.sort(a.reshape(len(a),-1),axis=1)[:,-area//AREA:].sum(1)
        else:
            h=np.sort(a.reshape(len(a),-1),axis=1)[:,::-1].cumsum(1)
            best=(1+(h<target).sum(1))*AREA
        print(name,'free',area,target,'area optimum,rounded',round(v.sum()*AREA,2),total,
              'islands',n,'mass optimal, rounded, test %',np.round(100*np.array([mass,tr,te]),4),
              'individual span',np.round(np.percentile(best,[0,100])*(100 if area else 1.),4),flush=True)
        rows.append([name,area,target,v.sum()*AREA,mass,total,tr,te,n,best.min(),best.max()])
    return rows


def squares(a,b,name,side=20):
    ta=sweep(a,side);tb=sweep(b,side)
    records=[]
    for k in (1,2,3):
        def den(m):
            return np.concatenate([cut(m[i:i+20],side//2,k) for i in range(0,len(m),20)])
        x,y=den(ta),den(tb)
        for relative in [True,False]:
            if relative:
                plan,eff,used=active(ta,side,k,x)
            else:
                # A common denominator is available for k=1 directly.
                if k!=1:continue
                h=ta.min(0)
                plan=np.array([np.unravel_index(h.argmax(),h.shape)])
            va=check(plan,side/4,ta);vb=check(plan,side/4,tb)
            points=LO+side//2+2*plan
            if relative:assert abs((va/x).min()-eff)<1.e-8
            vals=[va.min(),va.max(),(va/x).min(),vb.min(),vb.max(),(vb/y).min()]
            print(name,side,k,'relative' if relative else 'absolute',points.tolist(),
                 'train, test min max eff %',np.round(np.array(vals)*100,3),flush=True)
            records.append([name,side,k,int(relative),*points.ravel(),*([None]*(6-2*k)),*vals])
    return records


def checks():
    # Independent brute force on small instances. Every integral
    # solution is feasible for its fractional relaxation.
    import itertools
    rng=np.random.default_rng(3412)
    for t in range(20):
        a=rng.random((5,3,4))
        a/=a.sum((1,2))[:,None,None]
        p=fractional(a,5*AREA,None)
        q=fractional(a,None,.4)
        best=max(a.reshape(5,12)[:,j].sum(1).min() for j in itertools.combinations(range(12),5))
        assert (a*p).sum((1,2)).min()>=best-1.e-8
        assert (a*q).sum((1,2)).min()>=.4-1.e-8
        if best>=.4:assert q.sum()<=5+1.e-8
    print('enumeration checks passed')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=6)
    p.add_argument('--sets',nargs='+',default=list(SET))
    p.add_argument('--out')
    p.add_argument('--reverse',action='store_true')
    p.add_argument('--skip-lp',action='store_true')
    p.add_argument('--pool',action='store_true')
    z=p.parse_args()
    checks()
    a=read(12,z.count);b=read(12+z.count,z.count)
    if z.reverse:a,b=b,a
    if z.pool:a=b=(a+b)/2
    fr=[];sq=[]
    for name in z.sets:
        labels,x,y=groups(a,b,name)
        for side in [20,10]:sq.extend(squares(x,y,name,side))
        if not z.skip_lp and name in ['core','either']:fr.extend(fragmented(x,y,name))
    if z.out:
        for code,head,rows in [
           ('free','group,area,target,optimal_area,optimal_mass,rounded_area,train_min,test_min,components,individual_min,individual_max',fr),
           ('squares','group,side,n,relative,s1,b1,s2,b2,s3,b3,train_min,train_max,train_eff,test_min,test_max,test_eff',sq)]:
            if not rows:continue
            with open(z.out+'-'+code+'.csv','w',newline='') as f:
                w=csv.writer(f);w.writerow(head.split(','));w.writerows(rows)
