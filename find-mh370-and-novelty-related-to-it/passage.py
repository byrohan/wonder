"""Season-matched, multi-year Réunion vicinity tests. Python interface to local C++."""
from datetime import date
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import subprocess
import numpy as np

from history import ROOT,FIRST,N
from sources import DATA,features
from transport import GEOD

METRICS=['lon','lat','days','status','west60','latitude60']
for name in ['r50','r100','r200','r300','north10','north5','south5','south10']:
    METRICS.extend([name+'_first',name+'_last'])
assert len(METRICS)==22
YEARS=[2012,2013,2014,2015,2016]
DAYS=(date(2015,7,29)-date(2014,3,8)).days
assert DAYS==508
# z (m), downwind fraction, extra speed (m/s), left angle (degrees)
PARAM={
   'current0':(0,0.,0.,0.),
   'wind0':(0,.012,0.,0.),
   'left20z0':(0,.012,.1,20.),
   'left10z0':(0,.012,.1,10.),
   'current15':(15,0.,0.,0.),
   'wind15':(15,.012,0.,0.),
   'left20':(15,.012,.1,20.),
   'left10':(15,.012,.1,10.),
   'straight':(15,.012,.1,0.),
   'slower':(15,.012,.05,20.),
}
EXACT={'north':(94.4541,-33.8739),'south':(87.8279,-37.94154),'example':(92.8,-35.6)}
LAT=np.arange(28.,40.01,.25)
LABELS=[f'{v:.2f}S' for v in LAT]+list(EXACT)
LIB=DATA/'passage_v2.so'

def compile_lib():
    LIB.parent.mkdir(exist_ok=True)
    subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','-ffp-contract=off','-Wall','-Wextra',
                    'passage.cpp','-o',str(LIB)],check=True)

@lru_cache(maxsize=1)
def load():
    if not LIB.exists() or LIB.stat().st_mtime<Path('passage.cpp').stat().st_mtime:
        compile_lib()
    fun=ct.CDLL(str(LIB.resolve())).advect
    def arr(dtype,n):
        return np.ctypeslib.ndpointer(dtype=dtype,ndim=n,flags='C_CONTIGUOUS,ALIGNED')
    I,F=ct.c_int,ct.c_double
    fun.argtypes=[arr(np.int16,4),arr(np.float32,4),arr(np.float64,1),I,
                  arr(np.float64,2),arr(np.float64,2),I,I,F,F,F,F,F,F,ct.c_uint64,F,I,I,F,F]
    fun.restype=I
    return fun

@lru_cache(maxsize=2)
def fields(z):
    return tuple(np.load(ROOT/f'{name}.npy',mmap_mode='r') for name in (f'current{z}','r2','r2_y'))

def simulate(x,first,model,duration=DAYS,step=6,walk=9.26,seed=508370,
             start=19.5/60/24,offset=.5,monitor=True,subnoise=1,arrays=None,slip=0j):
    z,wind,add,angle=PARAM[model]
    c,w,y=fields(z) if arrays is None else arrays
    days=len(c)
    if (c.shape!=(days,208,304,2) or w.shape!=(days*4,34,62,2) or y.shape!=(34,)
        or days>3000 or not np.all(np.diff(y)>0)):
        raise ValueError('field layout or date count')
    begin=(first-FIRST).days+start
    steps=round(duration*24/step)
    if not 0<steps<=20000 or begin<offset or begin+duration>=days-1:
        raise ValueError('integration interval')
    x=np.require(x,dtype=np.float64,requirements=['C','A'])
    if x.shape!=(len(x),2) or len(x)>5_000_000 or not np.isfinite(x).all():
        raise ValueError('start data')
    out=np.empty((len(x),len(METRICS)),dtype=np.float64)
    err=load()(c,w,y,days,x,out,len(x),steps,begin,duration,wind,add,angle,walk,
               seed,offset,int(monitor),subnoise,slip.real,slip.imag)
    if err!=0:
        raise ValueError('native integration failure',err)
    return out

def origins(n,seed=18370,band=20):
    # 0.25° strips measured on the arc. Uniform in latitude within each strip.
    # A paired design across years and physics keeps initial and noise draws fixed.
    a=np.asarray(features('arc7')[0]['geometry']['coordinates'])
    assert np.all(np.diff(a[:,1])>0) and a[0,1]<-40.125 and a[-1,1]>-27.875
    rng=np.random.default_rng(seed)
    phi=-np.repeat(LAT,n)+rng.uniform(-.125,.125,n*len(LAT))
    lon=np.interp(phi,a[:,1],a[:,0])
    left=np.interp(phi-.025,a[:,1],a[:,0])
    right=np.interp(phi+.025,a[:,1],a[:,0])
    hdg=GEOD.inv(left,phi-.025,right,phi+.025)[0]
    offset=rng.uniform(-band,band,len(phi))*1852
    x,y,_=GEOD.fwd(lon,phi,hdg+90,offset)
    return np.vstack([np.column_stack((x,y)),np.repeat(list(EXACT.values()),n,axis=0)])
