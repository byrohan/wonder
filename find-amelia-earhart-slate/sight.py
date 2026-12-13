"""Link a dawn Sun error to the turn time, location and fuel-limited end."""
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import argparse,subprocess,time
import numpy as np
from morning import a,FORECASTS,ROOT,SHOT,START,pathpop,CURRENT,OLD,ROT
from ranking import Chart
from dependence import BASE

SHAPES=('observed','centered','sym','normal','fine','twice','flip','east10','west10')
WINDOWS={'NW':(88,-12),'east':(14,22),'Baker':(-48,-20),'inshore':(2,-14),
         'S2':(-48,-16),'A':(85,-15),'S10':(-45,-15)}
FIELDS=('raw','gray','NW','east','Baker','inshore','S2','A','S10','gap8','early',
        'clamp','north','weight2','turn_s','turn_b','turn_hr','err','ctr','m2')
LO=np.array([-180,-120])
SHAPE=(380,240)


@lru_cache(None)
def kernel():
    ROOT.mkdir(exist_ok=True,parents=True)
    src=Path(__file__).resolve().with_name('final_leg.cpp')
    dest=(ROOT/'morning.so').resolve()
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC',str(src),'-o',str(dest)],check=True)
    f=ct.CDLL(str(dest)).propagate
    buf=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,ct.c_int]+[ct.c_double]*3+[buf]*7
    f.restype=ct.c_int
    return f


@lru_cache(None)
def weather():
    m=a.Winds()
    assert np.array_equal(m.x,np.arange(155,191)) and np.array_equal(m.y,np.arange(-10,10))
    return np.ascontiguousarray(np.stack([m.grid(18+j/20)@ROT.T for j in range(121)]))


def errors(n,seed):
    rng=np.random.default_rng(seed)
    x=rng.choice(SHOT,n)
    sym=x*rng.choice([-1.,1.],n)
    g=rng.normal(size=n)
    return dict(observed=x,centered=x-SHOT.mean(),sym=sym,normal=g*SHOT.std(),fine=5*g,
                twice=(x+rng.choice(SHOT,n))*.5,flip=-x,east10=sym+10,west10=sym-10)


def which(x,error,fix=0):
    # A positive altitude error places the observer closer to the Sun.
    # b is positive towards the Sun. Use the corresponding estimated
    # advance speed to intersect b=0. Do not condition on true crossing.
    assert fix in (0,3,6)
    b=x[:,1].copy()
    if fix:b+=x[:,12:11+2*fix:2].sum(1)/12
    assert np.all(x[:,3]>0.)
    t=START+fix/12-(b+error)/x[:,3]
    return t,(t>=max(18.7,START+fix/12))&(t<=19.3)


def plan(n,seed,legs=64):
    rng=np.random.default_rng(seed)
    scale=rng.uniform(15,45,n)/240
    u=rng.gamma(4,scale[:,None],(n,legs))
    return np.c_[rng.choice([-1.,1.],n),u]


def fly(x,t,g,z,chart,k,steer=1.,residual=1.,step=.1):
    forecast=-FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    center=(OLD-CURRENT)*60@ROT.T*chart
    dst=np.empty((len(x),14))
    assert x.shape==(len(t),39) and len(t)==len(g)==len(z)
    assert np.min(g)>=0 and np.min(x[:,6])>abs(forecast[1])
    buf=[np.ascontiguousarray(v,dtype=float) for v in [center,x,t,g,z]]
    code=kernel()(len(x),z.shape[1]-1,step,residual,-steer*forecast[1],weather(),*buf,dst)
    assert code==0,code
    return dst


def summarize(y,weights,g,e,map_,cap=87.,detection=.9,silence=True,glare=True):
    sb=y[:,:2]
    how,side,bak,r0=y[:,2:6].T
    last=y[:,6:9].max(1)
    ok=(last<=r0)&(last<=cap)
    reach=np.where(side>0,20.,8.) if glare else np.full_like(side,15.)
    vis=np.clip((reach-how)/(reach*2/3),0.,1.)
    p=ok*(1-.9*vis)*(1-.6*np.clip((10.-bak)/7.,0.,1.))
    slots=(g[:,None]>np.arange(32,183,30)).sum(1)
    if silence:p*=BASE[slots]
    gray=map_.mask(*(sb@ROT).T)
    u=weights*p[:,None]
    w=u*(1-detection*gray[:,None])
    data=[*[(abs(sb-loc)<(5 if name in ('A','S10') else 10)).all(1) for name,loc in WINDOWS.items()],
          np.linalg.norm(sb-WINDOWS['NW'],axis=1)<8,g<62,y[:,13]>0,sb[:,0]>0]
    sums=np.column_stack([u.sum(0),gray@u,*[v@w for v in data],(w*w).sum(0),
                          y[:,9:12].T.__matmul__(w).T,e@w,w.sum(0),y[:,10]**2@w])
    assert sums.shape==(2,len(FIELDS))
    grid=np.zeros((2,*SHAPE),dtype=float)
    cell=np.floor(sb-LO).astype(int)
    keep=((cell>=0)&(cell<SHAPE)).all(1)
    for j,v in enumerate(w.T):
        np.add.at(grid[j],tuple(cell[keep].T),v[keep])
    return sums,grid


def scenarios():
    # name, sight, sight step, fuel index, compensation, residual, switches
    for name in SHAPES:
        yield name,name,0,0,1.,1.,{}
    for name,i,f,c,d in [('later',3,0,1.,1.),('late',6,0,1.,1.),('fast',0,1,1.,1.),
                          ('slow',0,2,1.,1.),('half',0,0,.5,1.),('heading',0,0,0.,1.),
                          ('grid',0,0,1.,0.)]:
        yield name,'sym',i,f,c,d,{}
    for name,settings in [('noshade',dict(detection=0.)),('dim',dict(detection=.5)),
                          ('noquiet',dict(silence=False)),('noglare',dict(glare=False)),
                          ('close',dict(cap=65.)),('far',dict(cap=130.))]:
        yield name,'sym',0,0,1.,1.,settings


def one(x,f,chart,k,seed,map_,step,light=False):
    s=errors(len(x),seed)
    dt=plan(len(x),seed+601)
    memo={}
    for name,label,j,b,c,d,w in scenarios():
        if light and name not in ('sym','fine'):continue
        key=(label,j,b,c,d)
        if key not in memo:
            e=s[label]
            t,p=which(x,e,j)
            p&=f[:,b]>=0
            v,g=x[p],f[p,b]
            y=fly(v,t[p],g,dt[p],chart,k,c,d,step)
            out=(y,v[:,9:11],g,e[p])
            if name=='sym':memo[key]=out
        else:out=memo[key]
        z,h=summarize(*out,map_,**w)
        yield name,z,h


def run(start,count,step=.1,light=False,n=20000):
    root=ROOT/f'summary_{n}_{step:g}_{int(light)}'
    root.mkdir(exist_ok=True,parents=True)
    m=Chart()
    t0=time.monotonic()
    for i in range(start,start+count):
        for k in FORECASTS:
            for j in (0,1):
                key=root/f'{i}_{k}_{j}.npz'
                if key.exists():continue
                x,f=pathpop(73409+i*100,k,j,n,cache=(i<12))
                labels,sums,maps=zip(*one(x,f,j,k,30038+i*1231+j,m,step,light))
                tmp=key.with_suffix('.part.npz')
                np.savez_compressed(tmp,names=labels,values=np.stack(sums),grid=np.array(maps,dtype='f'))
                tmp.replace(key)
                print('RESULT',i,k,j,'n',len(x),'sec',round(time.monotonic()-t0,2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--step',type=float,default=.1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--light',action='store_true')
    a0=p.parse_args()
    run(a0.start,a0.count,a0.step,a0.light,a0.n)
