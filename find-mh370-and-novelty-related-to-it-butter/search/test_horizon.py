"""Validate straight rays against brute force, artificial terrain and denser sampling."""
from .horizon import build,run,dem,gc,D,R,ANGLES,FIELDS,COUNTS
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
def brute(z,rows,i,j,increment=10,theta=0):
    phi=rows[i,3]+np.radians(theta)
    dx=np.cos(phi)/rows[i,1];dy=np.sin(phi)/rows[i,2]
    offsets=np.arange(10,1000,20)
    # Explicitly compare each ray to the bed, independent of horizon updates.
    v={}
    for s in [-1,1]:
        xx=np.arange(0,991,increment,dtype=float)
        depth=map_coordinates(z,[i+dy*s*xx,j+dx*s*xx],order=1,output=float)-z[i,j]
        if not np.all(np.isfinite(depth)):return np.full(11,255)
        for k,m in enumerate(offsets):
            end=int(m/increment);floor=depth[:end]
            rel=xx[:end]/m
            profile=rel*depth[end]
            req=np.max((floor[1:]-profile[1:]-(1.-rel[1:]))/rel[1:],initial=-1e6)
            v[s,k]=np.array([req>h for h in [100,125,150,200]]+
                  [np.any(floor[1:]>profile[1:]+150.*rel[1:]+q*(1-rel[1:])+1e-9) for q in [0.,10.]]+
                  [m*m+(depth[end]+149)**2>1000**2])
    results=np.zeros(11,int)
    for n in [80,85,90]:
        for k in range(n):
            l=v.get((-1,k),np.ones(7,bool));r=v.get((1,n-1-k),np.ones(7,bool))
            if n==85:
                results[:6]+=l[:6]&r[:6]
                results[6]+=int((l[2] or l[6]) and (r[2] or r[6]))
                results[7]+=int(l[6] and r[6])
            else:results[8 if n==80 else 9]+=l[2] and r[2]
    results[10]=sum(int(val[2]) for val in v.values())
    return results
def tests():
    f=build();rows=gc();z=dem()
    r=np.zeros((61,6));r[:,1:3]=100
    a=np.zeros((61,61),np.float32)
    sites=np.array([[30,30]],np.int32)
    for hills in ['flat','slope','one','two','edge']:
        zz=a.copy()
        if hills=='slope':zz+=np.arange(61)[None,:]*19
        if hills in ('one','two','edge'):zz[:,33]=165
        if hills=='two':zz[:,27]=165
        if hills=='edge':zz[:,25]=np.nan
        q=run(f,zz,r,sites)[0]
        print(hills,q)
        assert np.array_equal(q,brute(zz,r,30,30)),hills
        if hills in ('flat','slope'):assert q[2]==0
        if hills=='one':assert 0<q[2]<43
        if hills=='two':assert q[2]>43
        if hills=='edge':assert np.all(q==255)
    ij=np.load(D/'centres.npy',mmap_mode='r')
    orig=np.load(D/'views0.npy',mmap_mode='r')
    good=(orig[:,2]>0)&(orig[:,2]<255)
    rng=np.random.default_rng(93245)
    trial=np.r_[rng.choice(np.flatnonzero(good),80,replace=False),rng.choice(len(ij),20,replace=False)]
    for n,id_ in enumerate(trial):
        orientation=ANGLES[n%4]
        point=ij[id_]
        c=run(f,z,rows,point[None,:],orientation)[0]
        b=brute(z,rows,*point,theta=orientation)
        assert np.array_equal(c,b),(id_,c,b)
    print('100 independent ray comparisons passed')
    out=[]
    for label,b in [('all',orig[:,2]<255),('any',good),('high',good&(orig[:,2]>=20))]:
        sel=rng.choice(np.flatnonzero(b),min(30000,int(b.sum())),replace=False)
        for refine in [1,2,4,10]:
            y=run(f,z,rows,ij[sel],0,refine)
            delta=y[:,2].astype(int)-orig[sel,2].astype(int)
            ok=y[:,0]!=255
            out.append(dict(group=label,step_m=10/refine,tested=len(sel),usable=int(ok.sum()),
                            pct_equal=100.*np.mean(delta[ok]==0),max_delta=int(abs(delta[ok]).max()),
                            p95_abs=float(np.quantile(abs(delta[ok]),.95)),mean_delta=float(delta[ok].mean()),
                            mean_abs=float(np.abs(delta[ok]).mean())))
    tab=pd.DataFrame(out)
    tab.to_csv(R/'ray_convergence.csv',index=False,float_format='%.6f');print(tab.round(4).to_string(index=False))
if __name__=='__main__':tests()
