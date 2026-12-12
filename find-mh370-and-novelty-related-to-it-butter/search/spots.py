"""Score native display tiles independently of contact positions; no coordinates are supplied."""
import ctypes as ct,subprocess,sys,time,hashlib
from pathlib import Path
import numpy as np
import rasterio
from rasterio.windows import Window
from sea import verify,FILES,ROOT
D=ROOT/'search'; R=Path('results/search')
for folder in [D,R]:folder.mkdir(parents=True,exist_ok=True)
def compile_filter():
    lib=D/'spots.so'
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','search/spots.cpp','-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).extract
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_void_p];f.restype=None
    return f
def calc(f,w,nr,nc):
    assert w.shape==(nr*20+8,nc*20+8)
    v=np.ascontiguousarray(w,np.uint16)
    p=np.zeros((nr,nc,4),np.uint8)
    f(v.ctypes.data,v.shape[1],nr,nc,p.ctypes.data)
    return p
def run(key,shift,f):
    start=time.time()
    with rasterio.Env(GDAL_CACHEMAX=512*1024**2),rasterio.open(ROOT/f'{key}.tif') as ds:
        nr,nc=(ds.height-shift)//20,(ds.width-shift)//20
        out=np.zeros((nr,nc,4),np.uint8)
        for r in range(0,nr,128):
            for c in range(0,nc,128):
                h,w=min(nr-r,128),min(nc-c,128)
                y,x=r*20+shift-4,c*20+shift-4
                a,b=max(0,y),max(0,x)
                win=Window(b,a,min(ds.width,x+w*20+8)-b,min(ds.height,y+h*20+8)-a)
                z=ds.read(1,window=win)
                if not z.max() or z.min()>=256:continue
                if z.shape!=(20*h+8,20*w+8):
                    z=np.pad(z,((a-y,20*h+8-z.shape[0]-a+y),(b-x,20*w+8-z.shape[1]-b+x)))
                out[r:r+h,c:c+w]=calc(f,z,h,w)
        rr,cc=np.nonzero(out[:,:,0])
        data=np.empty((len(rr),5),np.uint16)
        data[:,0]=rr;data[:,1]=cc;data[:,2:]=out[rr,cc,1:]
        name=D/f'spots_{key}_{shift}.npy'
        np.save(name,data)
        print(key,shift,len(rr),hashlib.sha256(name.read_bytes()).hexdigest(),round(time.time()-start,1),'s',flush=True)
if __name__=='__main__':
    f=compile_filter()
    for key in sys.argv[1:] or ['tow','auv','gp','dhj']:
        verify(ROOT/f'{key}.tif',FILES[key])
        for shift in (0,10):run(key,shift,f)
