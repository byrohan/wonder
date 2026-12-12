"""Measure local information in non-overlapping 20 by 20 native pixels. Memory bounded."""
from pathlib import Path
import ctypes as ct,sys,subprocess
import numpy as np
import rasterio
from rasterio.windows import Window
from sea import verify,FILES,ROOT
D=ROOT/'visibility'
R=Path('results/visibility')
D.mkdir(exist_ok=True)
R.mkdir(exist_ok=True)
def compile_core():
    so=D/'local.so'
    subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared','visibility.cpp','-o',str(so)],check=True)
    f=ct.CDLL(str(so.resolve())).measure
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_void_p]; f.restype=None
    return f
def measure(f,t,n):
    h,w=t.shape
    a=np.ascontiguousarray(t,np.uint16)
    b=np.zeros((h//n,w//n,10),np.float32)
    f(a.ctypes.data,h,w,n,b.ctypes.data)
    return b
def scan(k,n=20,offset=0):
    f=compile_core()
    verify(ROOT/f'{k}.tif',FILES[k])
    out=D/f'{k}_{n}_{offset}.npy'
    with rasterio.Env(GDAL_CACHEMAX=256*1024**2),rasterio.open(ROOT/f'{k}.tif') as ds:
        h,w=(ds.height-offset)//n,(ds.width-offset)//n
        a=np.zeros((h,w,10),np.float32)
        # Band-shaped task across the Indian Ocean. Skip empty chunks.
        for y in range(0,h,128):
            for x in range(0,w,128):
                wh=Window(x*n+offset,y*n+offset,min(128,w-x)*n,min(128,h-y)*n)
                t=ds.read(1,window=wh)
                if t.max()==0 or t.min()>=256: continue
                a[y:y+128,x:x+128]=measure(f,t,n)
        i,j=np.nonzero(a[:,:,0])
        r=np.c_[i.astype(np.float32),j.astype(np.float32),a[i,j]]
        np.save(out,r)
        print(k,n,offset, r.shape, 'present pixels',int(r[:,2].sum(dtype=float)), 'full',int((r[:,2]==n*n).sum()), 'uniform full',int(((r[:,2]==n*n)&(r[:,3]==1)).sum()),flush=True)
if __name__=='__main__':
    for k in ['gp','tow','dhj','auv']:scan(k,20,int(sys.argv[1]) if len(sys.argv)>1 else 0)
