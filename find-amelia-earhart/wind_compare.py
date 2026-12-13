"""Probe wind differences along an idealized flight with NOAA PSL subsets."""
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
BASE = 'https://psl.noaa.gov/thredds/ncss/grid/Datasets/'
TIMES = np.array([6.,10.5,19.])
PATHS = {'Ontario':((159+7/60,-4.55),(165.38,-2.98),(183.3833,.8067)),
         'Steamer':((159+7/60,-4.55),(167.1427,-1.5154),(183.3833,.8067))}


def fetch(kind,year=2010,level=850):
    var = 'vwnd'
    folder = {'v2':'20thC_ReanV2/pressure/',
              'ncep':'ncep.reanalysis/pressure/'}[kind]
    url = BASE+folder+f'{var}.{year}.nc'
    opt = dict(var=var,north=2.5,south=-7.5,east=187.5,west=155)
    if level:
        opt.update(vertCoord=level)
    d0,d1 = ('07-02','07-03') if year==1937 else ('06-01','09-01')
    opt.update(horizStride=1,time_start=f'{year}-{d0}T00:00:00Z',time_end=f'{year}-{d1}T00:00:00Z',
               timeStride=1,accept='netcdf')
    f = ROOT/f'{kind}_{var}_{level}_{year}.nc'
    ROOT.mkdir(exist_ok=True,parents=True)
    if not f.is_file():
        time.sleep(3)
        tmp = f.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','--max-time','300',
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


def corr(a,b):
    x = a-np.mean(a,axis=-1,keepdims=True)
    y = b-np.mean(b,axis=-1,keepdims=True)
    return np.sum(x*y,axis=-1)/np.sqrt(np.sum(x*x,axis=-1)*np.sum(y*y,axis=-1))


def stats(a,b):
    # Moving blocks account for serial dependence, with a circular wrap.
    g = np.random.default_rng(606)
    i = (g.integers(len(a),size=(5000,14,1))+np.arange(7))%len(a)
    i = i.reshape(5000,-1)[:,:len(a)]
    ci = np.percentile(corr(a[i],b[i]),[2.5,97.5])
    print('SD',np.round([a.std(),b.std()],2),'r',round(float(corr(a,b)),3),
          '7d block range',ci.round(3),'same sign',round(float(np.mean(a*b>0)),2),
          'RMS change',round(float(np.sqrt(np.mean((a-b)**2))),2))


def compare(a,b,level):
    h = np.arange(6.,19.01,.25)
    path = [PATHS['Steamer'][1]]*3
    station = trace(a,path,h,level=level)-trace(b,path,h,level=level)
    fixed = (station[:,1:]+station[:,:-1])/2
    f,g = fixed[:,:18].mean(axis=1),fixed[:,28:].mean(axis=1)
    print('Fixed point early 06-1030 vs late 13-19')
    stats(f,g)
    for name,path in PATHS.items():
        d = trace(a,path,h,level=level)-trace(b,path,h,level=level)
        print(name,'early 06-1030 vs late 13-19')
        # Trapezoidal means of the linearly interpolated discrepancies.
        mid = (d[:,1:]+d[:,:-1])/2
        u,v = mid[:,:18].mean(axis=1),mid[:,28:].mean(axis=1)
        stats(u,v)
        rng = np.random.default_rng(606)
        for width in (7,14):
            i = (rng.integers(len(f),size=(5000,14,1))+np.arange(width))%len(f)
            i = i.reshape(5000,-1)[:,:len(f)]
            gap = corr(f[i],g[i])-corr(u[i],v[i])
            print(name,'station minus moving correlation',round(float(corr(f,g)-corr(u,v)),3),
                  'block length',width,np.percentile(gap,[2.5,97.5]).round(3))
        print(name,'06 vs 18 (no time interpolation)')
        stats(d[:,0],d[:,48])
        print(name,'1030 vs 1630')
        stats(d[:,18],d[:,42])
    path = [PATHS['Steamer'][1]]*3
    d = trace(a,path,[6.,18.],level=level)-trace(b,path,[6.,18.],level=level)
    print('Fixed point near steamer, 06 vs 18')
    stats(d[:,0],d[:,1])


def july():
    from crossing import Winds
    v2 = fetch('v2',1937,0)
    v3 = Winds()
    hrs = np.arange(6.,19.01,.25)
    alt = np.interp(hrs,[6.5,7.3,18.5,19.2],[10000,8000,8000,1000])
    levels = 1013.25*(1.-6.87535e-6*alt)**5.2561
    for name,path in PATHS.items():
        ll = np.array([np.interp(hrs,TIMES,c) for c in np.array(path).T]).T
        a = trace(v2,path,hrs,1,levels)[0]
        b = np.array([v3.at(t,p[None,:],z)[0,1] for t,p,z in zip(hrs,ll,alt)])
        d = a-b
        mid = .5*(d[:-1]+d[1:])
        print('1937',name,'V2 minus V3, early / late mean and 06,1030,13,16,18,19',np.round(
              [mid[:18].mean(),mid[28:].mean(),*d[[0,18,28,40,48,52]]],2))


YEARS = (2010,1950,1980)
LEVELS = (850,700)


def samples():
    for yr in YEARS:
        for level in LEVELS:
            print('JJA',yr,level,flush=True)
            yield yr,level,fetch('ncep',yr,level),fetch('v2',yr,level)


if __name__=='__main__':
    july()
    for yr,level,a,b in samples():
        compare(a,b,level)
