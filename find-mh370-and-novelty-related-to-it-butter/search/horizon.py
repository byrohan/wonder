"""Compute terrain screens over observed seabed and a 65 km corridor around the arc."""
from .terrain_grid import gc,dem,D,R,geo,NR,NC
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct, numpy as np, subprocess, time, sys,hashlib
FIELDS='100m 125m 150m 200m zero_object tall_10m slant no_reach spacing1600 spacing1800 single_look'.split()
COUNTS=np.array([85]*8+[80,90,100])
ANGLES=[0,-15,15,90]
def build():
    path=D/'horizon.so'
    subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3','search/horizon.cpp','-o',str(path)],check=True)
    fn=ct.CDLL(str(path.resolve())).sweep
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_double,ct.c_int,ct.c_void_p]
    fn.restype=None
    return fn
def run(fn,z,rows,ij,theta=0,res=1):
    assert z.flags.c_contiguous and z.dtype==np.float32
    assert rows.flags.c_contiguous and rows.dtype==np.float64 and rows.shape==(len(z),6)
    p=np.ascontiguousarray(ij,np.int32)
    assert p.ndim==2 and p.shape[1]==2
    out=np.empty((len(p),len(FIELDS)),np.uint8)
    fn(z.ctypes.data,*z.shape,rows.ctypes.data,p.ctypes.data,len(p),np.radians(theta),res,out.ctypes.data)
    return out
def choose(z,rows):
    ij=[]
    for i,r in enumerate(rows):
        if not -40.8<=r[0]<=-31.5:continue
        jj=np.flatnonzero(np.isfinite(z[i]))
        dist=(r[4]-jj)*r[1]*np.cos(r[3])
        jj=jj[np.abs(dist)<65000]
        if len(jj):ij.append(np.c_[np.full_like(jj,i),jj])
    return np.concatenate(ij).astype(np.int32)
def main():
    fn=build();z=dem();rows=gc()
    ij=choose(z,rows)
    print('centres',len(ij),flush=True)
    np.save(D/'centres.npy',ij)
    for phi in ANGLES:
        name=D/f'views{phi}.npy'
        t=time.time();out=np.empty((len(ij),11),np.uint8)
        def one(start):
            x=slice(start,start+100000)
            out[x]=run(fn,z,rows,ij[x],phi)
        with ThreadPoolExecutor(max_workers=3) as pool:
            for j,_ in enumerate(pool.map(one,range(0,len(ij),100000))):
                if (j+1)%60==0: print('angle',phi,'million',(j+1)/10,'elapsed',round(time.time()-t,1),flush=True)
        good=out[:,0]!=255
        assert not np.any(out[good,0]<out[good,1]) and not np.any(out[good,1]<out[good,2]) and not np.any(out[good,2]<out[good,3])
        assert np.all(out[good,4]>=out[good,2]) and np.all(out[good,2]>=out[good,5])
        assert np.all(out[good,6]>=out[good,2]) and np.all(out[good,6]>=out[good,7])
        np.save(name,out)
        print('done',phi,good.sum(),np.round(out[good].mean(0)/COUNTS,5),round(time.time()-t,1),flush=True)
if __name__=='__main__':main()
