"""Small double-precision dynamic time warping kernel with a scalar reference."""
import ctypes as ct,subprocess
from pathlib import Path
import numpy as np
from functools import lru_cache
@lru_cache(maxsize=1)
def lib():
    target=Path('cache/warping.so').absolute()
    target.parent.mkdir(exist_ok=True)
    subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','warping.cpp','-o',str(target)],check=True)
    fn=ct.CDLL(str(target)).score
    vec=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[vec,vec]+[ct.c_int]*4+[vec]
    fn.restype=None
    return fn
def dtw(x,y,r=3):
    a,b=[np.ascontiguousarray(z,dtype='f8') for z in (x,y)]
    assert a.ndim==2 and b.ndim==1 and a.shape[1]>0 and len(b)>0 and r>=0
    v=np.zeros(len(a))
    lib()(a,b,a.shape[1],len(b),len(a),r,v)
    return v
def reference(x,y,r=3):
    n,m=len(x),len(y)
    z=np.full((n+1,m+1),np.inf)
    z[0,0]=0
    for i in range(1,n+1):
        for j in range(1,m+1):
            if -r-max(n-m,0)<=j-i<=r+max(m-n,0):
                if np.isfinite(x[i-1]) and np.isfinite(y[j-1]):
                    z[i,j]=min(z[i-1,j],z[i,j-1],z[i-1,j-1])+(float(x[i-1])-float(y[j-1]))**2
    return np.sqrt(z[-1,-1])
if __name__=='__main__':
    rng=np.random.default_rng(99)
    for n,m in [(42,42),(20,40),(39,13),(5,8)]:
        x=rng.normal(size=(12,n))
        y=rng.normal(size=m)
        x[2,2]=np.nan
        for r in (0,1,3,12,45):
            np.testing.assert_allclose(dtw(x,y,r),[reference(a,y,r) for a in x],atol=1e-12)
    print('240 scalar DTW comparisons passed')
