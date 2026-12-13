"""Check all new closest-pass and sector outputs on synthetic flights."""
import ctypes as ct
import subprocess
import numpy as np
from passes import RUN,DIST
from sea import ROT


def compile_probe(src,size):
    p=RUN/(src+'_check.so')
    code=f'''#include "{src}.cpp"
extern "C" void testline(int n,const double* xy,double* dest){{
    Craft f(vec(xy));
    for(int i=1;i<n;++i)
        f.move(18.25+i*.2,vec(xy+2*i)-f.pos);
    f.write(dest);
}}'''
    subprocess.run(['c++','-x','c++','-','-std=c++17','-shared','-O3','-fPIC','-o',str(p)],
                   check=True,input=code.encode())
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn=ct.CDLL(str(p.resolve())).testline
    fn.argtypes=[ct.c_int,ptr,ptr]
    fn.restype=None
    def evaluate(x):
        dst=np.empty(size)
        fn(len(x),np.ascontiguousarray(x,dtype=float),dst)
        return dst
    return evaluate


def validate():
    RUN.mkdir(parents=True,exist_ok=True)
    watch=compile_probe('watch',18)
    sector=compile_probe('sector',10)
    rng=np.random.default_rng(710)
    # Midpoints every 0.036 s. Include both endpoints to check the
    # sector boundaries on adjacent legs.
    n=20000
    step=np.arange(n)*.2/n
    err=np.zeros(4)
    for _ in range(40):
        raw=rng.normal(size=(14,2))*[21,11]+[-15,0]
        t=18.25+np.arange(len(raw))*.2
        times=(t[:-1,None]+step+.1/n).ravel()
        z=np.column_stack([np.interp(times,t,v) for v in raw.T])
        answer=watch(raw).reshape(2,-1)
        for centre,row in zip([[0.,0.],[-36.88,-6.57]],answer):
            dist=np.linalg.norm(z-centre,axis=1)
            err[0]=max(err[0],abs(dist.min()-row[0]))
            duration=np.array([np.sum(dist<r)*720/n for r in DIST])
            err[1]=max(err[1],abs(duration-row[4:]).max())
            for j,epoch in enumerate([19.5,20.5]):
                lo=min(dist[abs(times-epoch)<5/60].min(),15.)
                err[2]=max(err[2],abs(lo-min(15.,row[j+2])))
        en=z@ROT
        side=sector(raw).reshape(5,2)
        dist=np.linalg.norm(en,axis=1)
        heading=np.repeat(np.diff(raw,axis=0)@ROT,n,axis=0)
        for j,az in enumerate([67.,135.,115.,155.,0.]):
            clear=en[:,0]*np.sin(np.radians(az))+en[:,1]*np.cos(np.radians(az))>=0
            if j==4:clear=heading[:,1]*en[:,0]-heading[:,0]*en[:,1]>=0
            for a in (0,1):
                target=dist[clear==a].min(initial=25.)
                err[3]=max(err[3],abs(target-min(25.,side[j,a])))
    print('40 random 13-leg tracks. Max differences NM, s, NM, NM',err)
    assert np.all(err<[.01,.5,.02,.01])


if __name__=='__main__':validate()
