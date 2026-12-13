"""Independent checks by complete small grids and axis-separable plans."""
from itertools import combinations
from contextlib import redirect_stdout
import io
import numpy as np
from scipy.ndimage import label, find_objects
from bundle import solve,centre,matrices,CACHE
from sea import ROT,H


def brute():
    rng=np.random.default_rng(7319)
    for rep in range(36):
        k=1+rep%3
        length=2 if rep%2 else 4
        a=rng.uniform(0,1,(1+rep%7,5+rep%3,6))
        if rep%4==0:a=np.ceil(10*a)
        pts=np.indices(a.shape[1:]).reshape(2,-1).T
        sel=np.array(list(combinations(range(len(pts)),k)))
        for i in range(k):
            for j in range(i):
                sel=sel[(abs(pts[sel[:,i]]-pts[sel[:,j]])>=length).any(1)]
        b=a.reshape(len(a),-1)[:,sel].sum(2)
        opt=b.max(1)
        val=(b/opt[:,None]).min(0).max()
        with redirect_stdout(io.StringIO()):
            score,spots,relative,plans=solve(a,length//2,k)
        np.testing.assert_allclose(score,opt,rtol=1.e-11)
        assert abs(val-relative)<1.e-12
    print('brute-force matches',rep+1)


def cut(A,width,n):
    # Any three disjoint squares split into a single plus a pair by
    # one straight axis cut. Two of three pairs have the same separating
    # axis and share a square. Either it is isolated or lies in between.
    if n==1:return A.max((1,2))
    best=np.zeros(len(A))
    for B in (A,A.transpose(0,2,1)):
        m=B.max(2)
        a=np.maximum.accumulate(m,axis=1)
        b=np.maximum.accumulate(m[:,::-1],axis=1)[:,::-1]
        if n==2:
            best=np.maximum(best,(a[:,:-width]+b[:,width:]).max(1))
            continue
        # Three along the same axis.
        best=np.maximum(best,(a[:,:-2*width]+m[:,width:-width]+b[:,2*width:]).max(1))
        # Two in the prefix, split orthogonally.
        for C in (B,B[:,::-1,:]):
            p=np.maximum.accumulate(C[:,:-width],axis=1)
            u=np.maximum.accumulate(p,axis=2)
            v=np.maximum.accumulate(p[:,:,::-1],axis=2)[:,:,::-1]
            q=(u[:,:,:-width]+v[:,:,width:]).max(2)
            s=np.maximum.accumulate(C[:,::-1].max(2),axis=1)[:,::-1]
            best=np.maximum(best,(q+s[:,width:]).max(1))
    return best


def compare(name,r):
    keys,A=matrices(name,r)
    for k in (1,2,3):
        with np.load(CACHE/f'{name}-{2*r}-{k}.npz') as f:
            b=f['best']
            chk=cut(A,2*r,k)
            print('axis cut',name,2*r,k,'models',len(A),'max abs',np.max(abs(b-chk)))
            np.testing.assert_allclose(chk,b,atol=1.e-12)
    ratio=A/A.max((1,2))[:,None,None]
    grid=ratio.min(0)
    top=np.unravel_index(grid.argmax(),grid.shape)
    coord=centre(top,r)
    print('single',name,2*r,'robust',coord,'chart lon/lat',np.round(coord@ROT/60+H-[360,0],5))
    print(' relative min median max',np.round(np.percentile(ratio[:,top[0],top[1]],[0,50,100]),5))
    print(' abs mass % min median max',np.round(100*np.percentile(A[:,top[0],top[1]],[0,50,100]),5))
    for x,n in [(A.min(0),'raw_min'),(ratio.mean(0),'mean_ratio'),(A.mean(0),'mean_mass')]:
        o=np.unravel_index(x.argmax(),x.shape)
        print(' ',n,centre(o,r),round(x[o],5))
    for margin in (.01,.05,.1):
        near=grid>=grid.max()*(1-margin)
        t,groups=label(near,np.ones((3,3)))
        bounds=[(centre([x.start,y.start],r).tolist(),centre([x.stop-1,y.stop-1],r).tolist())
                for x,y in find_objects(t)]
        print(' within frac',margin,int(near.sum()),'centres, bounds',bounds)
    count=0
    for j,s in enumerate(keys):
        other=np.delete(ratio,j,axis=0).min(0)
        win=np.unravel_index(other.argmax(),other.shape)
        if win==top:count+=1
        else:print(' drop',s,'->',centre(win,r),'ratio',round(other[win],4))
    print(' unchanged',count,'of',len(keys))


if __name__=='__main__':
    brute()
    for s in [20,10]:
        for n in ['correct','dawn','broad','all']:compare(n,s//2)
