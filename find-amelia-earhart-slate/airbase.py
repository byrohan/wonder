"""Flight inputs copied and abridged from Pink R87, Wonder.
https://github.com/byrohan/wonder/tree/2051e209d09281539879a4c424b3758314be6e01/find-amelia-earhart
Retained just the functions required to build the paired flight population.
"""
from dataclasses import dataclass
from scipy.ndimage import map_coordinates
from reanalysis import load
from tracks import unit


# wind_compare.py
from hashlib import sha256
from pathlib import Path
from urllib.parse import urlencode
import os
import subprocess
import time
import numpy as np
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(os.environ.get('PAIR_ROOT','sources/windpairs'))
URL_BASE = 'https://psl.noaa.gov/thredds/ncss/grid/Datasets/'
TIMES = np.array([6.,10.5,19.])
PATHS = {'Ontario':((159+7/60,-4.55),(165.38,-2.98),(183.3833,.8067)),
         'Steamer':((159+7/60,-4.55),(167.1427,-1.5154),(183.3833,.8067))}


def fetch(kind,year=2010,level=850):
    var = 'vwnd'
    folder = {'v2':'20thC_ReanV2/pressure/',
              'ncep':'ncep.reanalysis/pressure/'}[kind]
    url = URL_BASE+folder+f'{var}.{year}.nc'
    opt = dict(var=var,north=2.5,south=-7.5,east=187.5,west=155)
    if level:
        opt.update(vertCoord=level)
    d0,d1 = ('07-02','07-03') if year==1937 else ('06-01','09-01')
    opt.update(horizStride=1,time_start=f'{year}-{d0}T00:00:00Z',time_end=f'{year}-{d1}T00:00:00Z',
               timeStride=1,accept='netcdf')
    f = ROOT/f'{kind}_{var}_{level}_{year}.nc'
    ROOT.mkdir(exist_ok=True,parents=True)
    if not f.is_file():
        time.sleep(9)
        tmp = f.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','--max-time','300','--retry','2','--retry-delay','15',
                        '--max-filesize','10000000','-fsSL','-o',str(tmp),url+'?'+urlencode(opt)],check=True)
        with netcdf_file(tmp,mmap=False) as g:
            assert g.variables[var].units==b'm/s'
        tmp.replace(f)
    with netcdf_file(f,mmap=False) as g:
        v = g.variables
        assert v[var].units==b'm/s'
        arrays = [v[k][:].astype(float) for k in ('time','level','lat','lon',var)]
    digest = sha256()
    for a in arrays:
        digest.update(np.ascontiguousarray(a,dtype='<f8').tobytes())
    sha = digest.hexdigest()
    check = Path('windpairs.sha256')
    if check.is_file():
        expected = {row.split()[1]:row.split()[0] for row in check.read_text().splitlines()}
        if expected.get(f.name)!=sha:
            raise ValueError(f.name+' changed')
    print(sha,f.name)
    t,p,y,x,w = arrays
    assert np.all(np.diff(t)==6) and np.max(abs(w))<100
    assert level==0 or (len(p)==1 and p[0]==level)
    assert len(t)==(5 if year==1937 else 369)
    assert t[0]==(np.datetime64(f'{year}-{d0}T00')-np.datetime64('1800-01-01T00'))/np.timedelta64(1,'h')
    return RegularGridInterpolator((t-t[0],p,y,x),w*3600/1852)


def trace(model,path,hrs,days=92,level=850.):
    hrs = np.array(hrs)
    lon,lat = [np.interp(hrs,TIMES,c) for c in np.array(path).T]
    t = 24*np.arange(days)[:,None]+hrs
    return model((t,np.zeros_like(hrs)+level,lat,lon))


# wind_compare.py
YEARS = (2010,1950,1980)
LEVELS = (850,700)


def samples():
    for yr in YEARS:
        for level in LEVELS:
            print('JJA',yr,level,flush=True)
            yield yr,level,fetch('ncep',yr,level),fetch('v2',yr,level)


# wind_replay.py
def pattern(a,b,level,path):
    h = np.arange(60,241)/10.
    d = trace(a,path,h,level=level)-trace(b,path,h,level=level)
    start = (.5*(d[:,:45]+d[:,1:46])).mean(axis=1)
    later = d[:,45:-1]
    x = (start-start.mean())/start.std()
    z = (later-later.mean(axis=0))/later.std(axis=0)
    # One linear projection per time step. A common day index preserves
    # covariance of the remaining discrepancies across the later leg.
    rho = x@z/len(x)
    eps = z-x[:,None]*rho
    assert np.max(abs(eps.mean(axis=0)))<1.e-10
    np.testing.assert_allclose(eps.T@eps/len(x)+np.outer(rho,rho),z.T@z/len(x),atol=1.e-10)
    return rho,eps


# crossing.py
H=np.array([183.3833,.8067])
START=np.array([159+7/60,-4-33/60])
LINE=unit(337.)
NORMAL=unit(67.)
DEG=np.pi/180
SCALE=60*np.array([np.cos(H[1]*DEG),1])
MODES=("none","mid","late","learn")


class Winds:
    def __init__(self,spread=False):
        date,y,x,p,data=load(1937,True,spread)
        assert date==np.datetime64("1937-07-02T00") and len(data)==9
        self.x=x
        self.y=y
        self.logp=np.log(p[::-1])
        self.data=data[:,::-1]

    def grid(self,t,altitude=None):
        altitude=np.interp(t,[6.5,7.3,18.5,19.2],[10000,8000,8000,1000]) if altitude is None else altitude
        logp=np.log(1013.25)+5.2561*np.log1p(-6.87535e-6*altitude)
        assert self.logp[0]<=logp<=self.logp[-1]
        i=min(7,int(t/3))
        u=t/3-i
        j=min(len(self.logp)-2,np.searchsorted(self.logp,logp)-1)
        w=(logp-self.logp[j])/(self.logp[j+1]-self.logp[j])
        a=(1-u)*self.data[i,j:j+2]+u*self.data[i+1,j:j+2]
        return (1-w)*a[0]+w*a[1]

    def at(self,t,p,altitude=None):
        grid=self.grid(t,altitude)
        coords=(p[:,1]-self.y[0],p[:,0]-self.x[0])
        return np.column_stack([map_coordinates(grid[:,:,k],coords,order=1,cval=np.nan)
                                for k in range(2)])


@dataclass
class Draws:
    speed: np.ndarray
    bias: np.ndarray
    noise: np.ndarray
    phase: np.ndarray
    measurement: np.ndarray
    bands: np.ndarray

    @classmethod
    def generate(cls,n,seed=370702):
        rng=np.random.default_rng(seed)
        return cls(rng.standard_normal(n),rng.standard_normal((n,2)),
                   rng.standard_normal((n,2)),rng.random(n),rng.standard_normal((n,2)),
                   rng.standard_normal((9,n,2)))
def move(pos,vel,dt):
    out=pos+dt/60*vel
    out[:,0]=pos[:,0]+dt/60*vel[:,0]/np.cos(pos[:,1]*DEG)
    return out


# encounter.py
NAURU=np.array([166+55/60,-32/60])
BASE=np.array([[165.38,-2.98],[167.28,-1.67],[167.1427,-1.5154],[166.75,-5/3]])
LABEL=['Ontario','old','card','Navy','moving']
MODES={'early':(165.,13.5,67.5,18.,0.),
       'updated':(165.38,23.,67.5,18.,-3.3),
       'ebyn':(165.38,23.,78.75,20.,-3.3)}
# Track-plane scales for our short-range closest-pass calculation.
XY=60*np.column_stack([np.cos(np.r_[BASE[:,1],BASE[2,1]]*DEG),np.ones(5)])
OBJ=np.vstack([BASE,BASE[2]])
MOTION=np.zeros((5,2))
MOTION[-1]=11*unit(340.)


def steer(nav,target,wind,speed):
    d=DEG*(target[:,0]-nav[:,0])
    lat=DEG*nav[:,1]
    e=np.sin(d)
    n=np.cos(lat)*np.tan(DEG*target[:,1])-np.sin(lat)*np.cos(d)
    vec=np.stack([e,n],axis=1)/np.hypot(e,n)[:,None]
    component=(vec*wind).sum(axis=1)
    projected=np.sqrt(speed**2+component**2-(wind**2).sum(axis=1))
    return vec*(projected+component)[:,None]-wind


# sight_window.py
# Jacobson Ontario navigation table rows 363-364, 10 and 11 GMT.
O0=np.array([165+22.13/60,-2-59.20/60])
O1=np.array([165+24.26/60,-2-58.90/60])
POINT=np.array([.5*(O0+O1),OBJ[-1]])
AXES=np.column_stack([60*np.cos(np.deg2rad(POINT[:,1])),[60,60]])
MOVE=np.array([(O1-O0)*AXES[0],MOTION[-1]])
WINDOWS=np.array([[-15,0],[-5,0],[-2,2],[-5,5],[-15,15]],float)
NAMES=['Ontario','steamer']


def interval(x,y,lat,lon,ux,uy,r=12.):
    """The relative displacement is (x,y)+s*(lat,lon), 0<=s<=1.
    Normalize heading to the positive y direction in a rotated frame.
    """
    vv=lat*lat+lon*lon
    assert np.min(vv)>1.e-12
    p=x*lat+y*lon
    disc=p*p-vv*(x*x+y*y-r*r)
    root=np.sqrt(np.maximum(disc,0.))
    left=np.where(disc>=0,np.maximum(0.,(-p-root)/vv),2.)
    right=np.minimum(1.,(-p+root)/vv)
    # Two forward half-planes, each bisecting a 90-degree viewing sector.
    for a in [-1.,1.]:
        h=ux-a*uy
        k=uy+a*ux
        c=x*h+y*k
        m=lat*h+lon*k
        bound=-c/np.where(m==0,1.,m)
        left=np.where(m>0,np.maximum(left,bound),left)
        right=np.where(m<0,np.minimum(right,bound),right)
        left=np.where((m==0)&(c<0),2.,left)
    return left,right


# memory_test.py
CASES = ('same','half','new','atfix','none','slow','fast')
LAGS = (5,15)


def control(nav,speed,aim,t,variant):
    split,kt,d2,s2,_ = MODES[variant]
    pred = np.where((nav[:,0]<split)[:,None],-kt*unit(112.5),-s2*unit(d2))
    target = np.broadcast_to(H,nav.shape)
    if aim and t<14:
        target = np.where((nav[:,0]<NAURU[0]-.15)[:,None],NAURU-[0,aim/60],target)
    return steer(nav,target,pred,speed),pred


def first(t0,n,dt,met,seed,aim,variant):
    draws = Draws.generate(n,seed)
    initial = 133+7*draws.speed
    residual = 4*draws.bias+np.array([0.,MODES[variant][-1]])
    a = np.tile(START,(n,1))
    nav = a.copy()
    seen = np.zeros((n,2,len(LAGS)))
    for j in range(round((10.5-t0)/dt)):
        t = round(t0+j*dt,7)
        t1 = round(t+dt,7)
        wind = met.at(t,a)+residual
        assert np.isfinite(wind).all()
        heading,pred = control(nav,initial,aim,t,variant)
        p = move(a,heading+wind,dt)
        nav = move(nav,heading+pred,dt)
        if t1>10.25:
            aa = (POINT-a[:,None])*AXES+(t-10.5)*MOVE
            bb = (POINT-p[:,None])*AXES+(t1-10.5)*MOVE
            lo,hi = interval(*np.moveaxis(aa,-1,0),*np.moveaxis(bb-aa,-1,0),
                             heading[:,0,None],heading[:,1,None])
            left = 60*(t-10.5+lo*dt)
            right = 60*(t-10.5+hi*dt)
            for k,m in enumerate(LAGS):
                seen[:,:,k] += np.maximum(0,np.minimum(right,0)-np.maximum(left,-m))/m
        a = p
    assert t1==10.5
    assert np.all((seen>=0)&(seen<=1+1.e-8))
    keep = np.flatnonzero(np.any(seen[:,:,1]>0,axis=1))
    return [x[keep] for x in (a,nav,seen,initial,5+10*draws.measurement[:,0],
                               11+3*draws.phase,draws.noise,draws.bias,draws.bands[0],
                               np.arange(n),np.full(n,t0))]


def finish(met,dt,aim,variant,early,case,accel,north=None):
    start,planned,seen,initial,change,fix,noise,old,fresh,idx,t0 = early
    n = len(start)
    a = start.copy()
    nav = planned.copy()
    speed = initial+accel*change
    hold = np.zeros(n,bool)
    heading = np.zeros_like(a)
    out = np.full((n,2),np.nan)
    end = np.zeros(n,bool)
    b = np.array([0.,MODES[variant][-1]])
    if case=='same':
        after = old
    elif case=='half':
        after = .5*old+np.sqrt(.75)*fresh
    elif case in ('new','atfix','slow','fast'):
        after = fresh
    elif case=='none':
        after = np.zeros_like(old)
    else:
        raise ValueError(case)
    for j in range(round((24-10.5)/dt)):
        t = round(10.5+j*dt,7)
        t1 = round(t+dt,7)
        error = np.where((fix>=t)[:,None],old,after) if case=='atfix' else after
        if case in ('slow','fast'):
            # Smoothly rotate into an independent error, preserving marginal SD.
            rho = np.exp(-(t-10.5)/(6. if case=='slow' else 2.))
            error = rho*old+np.sqrt(1.-rho**2)*fresh
        if north is not None:
            error = error.copy()
            error[:,1] = north(j,old[:,1])
        wind = met.at(t,a)+(4*error+b)
        bad = ~np.isfinite(wind).all(axis=1)
        end |= bad
        wind[bad] = 0.
        proposed,pred = control(nav,speed,aim,t,variant)
        heading = np.where(hold[:,None],heading,proposed)
        hold |= ((nav-H)*SCALE)@NORMAL > -60.
        p = move(a,heading+wind,dt)
        nav = move(nav,heading+pred,dt)
        reset = (fix>=t)&(fix<t1)
        nav[reset] = p[reset]+noise[reset]/6
        x0 = ((a-H)*SCALE)@NORMAL
        x1 = ((p-H)*SCALE)@NORMAL
        hit = (x0<0)&(x1>=0)&~end
        if hit.any():
            y0 = ((a[hit]-H)*SCALE)@LINE
            y1 = ((p[hit]-H)*SCALE)@LINE
            f = -x0[hit]/(x1[hit]-x0[hit])
            out[hit] = np.column_stack([t+f*dt,y0+(y1-y0)*f])
            end |= hit
        a = np.where(end[:,None],a,p)
        if end.all():
            break
    return out
