"""Blocked, two-sided, blind Kepler search. See README for conventions."""
from archive import *
from scipy.ndimage import gaussian_filter1d,maximum_filter1d
import ctypes as ct
import json
from functools import partial
from concurrent.futures import ProcessPoolExecutor
from numpy.ctypeslib import ndpointer
TREF=130.
CAD=.0204336
FOLD=ct.CDLL(str(Path('fold.so').resolve())).search
fp=ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
sp=ndpointer(dtype=np.float32,flags='C_CONTIGUOUS')
FOLD.argtypes=[ct.c_int,fp,sp,sp,ct.c_int,fp,ndpointer(dtype=np.int32,flags='C_CONTIGUOUS'),fp,fp]
FOLD.restype=None

def mad(x):
    return 1.482602218*np.median(abs(x-np.median(x)))

def phase(t,p,e):
    return (t-e+p*.5)%p-.5*p

def host(k):
    g=groups()[k]
    a=g['arch'][0] if g['arch'] else {}
    b=g['koi'][0] if g['koi'] else {}
    r=num(a.get('rstar'),num(b.get('koi_srad'),1))
    m=num(a.get('mstar'),num(b.get('koi_smass'),1))
    teff=num(a.get('teff'),num(b.get('koi_steff'),5772))
    return r,m,teff

def known(k):
    g=groups()[k]
    for x in g['arch']:
        yield x['KOI'], num(x['Period']),num(x['Epoch'])+67.,num(x['tdur'],4)/24,x['TTVflag'].startswith('t1')
    for x in g['koi']:
        yield x['kepoi_name'],num(x['koi_period']),num(x['koi_time0bk']),num(x['koi_duration'],4)/24,False

def mask(k,t,skip=0,scale=1):
    keep=np.ones(len(t),bool)
    for name,p,e,d,ttv in known(k):
        if not p>0 or abs(p-skip)<.0005*p:continue
        width=min(.18*p,scale*(np.clip(d,.03,1.25)*(1.32 if ttv else .85)+.021))
        keep&=~(abs(phase(t,p,e))<width)
    return keep

def blocks(t):
    # 54 consecutive 27-day blocks plus a short tail. Seeded assignment.
    b=((t-TREF)//27).astype(int)
    ids=np.random.default_rng(31249).permutation(54)[:18]
    return b,np.isin(b,ids)

def clean(k,skip=0,raw=False,inject=None):
    with np.load(D/f'{k}.npz') as f:
        t=f['TIME']
        y=f['LC_INIT']*1.e6
        model=f['MODEL_INIT']
    good=mask(k,t,skip)
    if not skip:good&=abs(model)<1.e-7
    if inject is not None:
        p,e,d,depth=inject
        y-=depth*np.clip((d/2-abs(phase(t,p,e)))/CAD+.5,0,1)
    b,val=blocks(t)
    good&=np.isfinite(y)
    flux=np.zeros(len(t))
    err=np.zeros(len(t))
    for j in np.unique(b):
        ind=np.flatnonzero(b==j)
        g=good[ind]
        if g.sum()<175:continue
        x=np.where(g,y[ind],0.).astype(float)
        if raw:
            detr=x
        else:
            # Smooth only within this block. Iteratively suppress outliers in the baseline.
            gg=g.copy()
            def smooth(v):return gaussian_filter1d(v.astype(float),24,mode='constant')
            for it in range(3):
                norm=smooth(gg)
                trend=smooth(x*gg)/np.maximum(norm,.015)
                detr=x-trend
                sig=mad(detr[g])
                gg=g&(abs(detr)<3.8*sig)
            g=g&(norm>.50)
        if g.sum()<150:continue
        detr-=np.median(detr[g])
        s=mad(detr[g])
        if not s>0:continue
        use=g&(abs(detr)<6*s)
        flux[ind[use]]=detr[use]
        err[ind[use]]=s
    return t,flux,err,val

def scale_noise(z,valid):
    # Scatter of complete or nearly complete duration windows under the null.
    a=np.r_[0.,np.cumsum(z)]
    s=np.r_[0,np.cumsum(valid)]
    grid=np.array([1,2,3,4,5,6,8,10,12,15,19,24,30,40,50,60])
    corr=[]
    for n in grid:
        nn=s[n:]-s[:-n]
        sel=nn>=.8*n
        vals=(a[n:]-a[:-n])[sel]/np.sqrt(nn[sel])
        corr.append(mad(vals) if len(vals)>200 else (corr[-1] if corr else 1.))
    return np.maximum(.5,np.interp(np.arange(61),grid,corr))

def grid(k,pmin=.70,pmax=180,drift=.38):
    r,m,_=host(k)
    c=.0756*np.clip(r/max(m,.1)**(1/3),.74,1.55)
    u=np.arange(pmin**(-1/3),pmax**(-1/3),-drift*c/(3*1465.))
    periods=u**-3
    width=np.maximum(c*periods**(1/3),.045)
    bins=np.clip(np.rint(5*periods/width),21,7999).astype(np.int32)
    return periods,bins

def scan(k,light,pmin=.70,pmax=180,drift=.38):
    t,y,err,val=light
    sel=(err>0)&~val
    if sel.sum()<8000:return []
    sig0=np.median(err[sel])
    w=(sig0/err[sel])**2
    z=np.zeros(len(t));z[sel]=-y[sel]/err[sel]
    noise=scale_noise(z,sel)
    p,bins=grid(k,pmin,pmax,drift)
    scores=np.zeros((len(p),6))
    FOLD(int(sel.sum()),t[sel]-TREF,(-y[sel]*w/sig0).astype('f4'),w.astype('f4'),len(p),p,bins,noise,scores)
    found=[]
    for offset,sign in [(0,1),(3,-1)]:
        v=scores[:,offset]
        peaks=np.flatnonzero((v==maximum_filter1d(v,15))&(v>4))
        top=[]
        for i in peaks[np.argsort(-v[peaks])]:
            if len(top)>=12:break
            if any(abs(p[i]-a[0])<max(.00015*p[i],2.2*scores[i,offset+2]*p[i]/1460.) for a in top):continue
            top.append((p[i],TREF+p[i]*(scores[i,offset+1]%1.),scores[i,offset+2],float(v[i]),sign))
        found+=top
    return found

def refine(light,trial):
    # Refine only in the discovery blocks. Integrate a box over a 29.4 min exposure.
    p,e,d,z,sign=trial
    t,y,s,val=light
    c=e+round((860-e)/p)*p
    ok=(s>0)&~val&(abs(phase(t,p,c))<2.2*d+CAD)
    tt=t[ok]; num=np.rint((tt-c)/p)
    residual=tt-(c+num*p)
    w=1./s[ok]**2
    a=-sign*y[ok]*w
    best=(-1.,p,e,d)
    for drift in np.linspace(-.4,.4,7)*d*p/1460:
        for shift in np.linspace(-.20,.20,5)*d:
            u=abs(residual-drift*num-shift)
            for width in d*np.array([.82,1.,1.18]):
                tr=np.clip((width*.5-u)/CAD+.5,0,1)
                score=np.dot(tr,a)/np.sqrt(np.dot(tr*tr,w)+1e-20)
                if score>best[0]:best=(score,p+drift,c+shift,width)
    return (*best[1:],z,sign)

def stats(light,trial):
    t,y,s,val=light
    p,e,d,z,sign=trial
    cut=s>0;t=t[cut];y=-sign*y[cut];s=s[cut];val=val[cut]
    n=np.rint((t-e)/p).astype(int)
    off=abs(t-e-n*p)
    tr=np.clip((.5*d-off)/CAD+.5,0,1)
    w=tr**2/s**2
    a=tr*y/s**2
    def metric(sel):
        ii=sel&(w>0)
        if ii.sum()==0:return [0.,0.,0.,0,0,0.]
        ids=n[ii]-n[ii].min()
        wt=np.bincount(ids,w[ii])
        sums=np.bincount(ids,a[ii])
        use=wt>0
        wt=wt[use];sums=sums[use]
        dep=sums.sum()/wt.sum()
        white=dep*np.sqrt(wt.sum())
        # Event-clustered standard error with a floor at white noise.
        a2=(sums-dep*wt)**2
        scatter=np.sqrt(max(np.sum(a2)*len(wt)/max(len(wt)-1,1),wt.sum()))
        emp=sums.sum()/scatter
        return [round(dep,3),round(white,3),round(emp,3),len(wt),int((sums>0).sum()),round(np.max(sums)/max(abs(sums.sum()),1e-8),3)]
    train=metric(~val);test=metric(val);all_=metric(s>0)
    odd=metric(n%2==1);even=metric(n%2==0)
    return dict(period=round(p,10),epoch=round(e,8),duration=round(d,7),sign=sign,grid=round(z,3),train=train,test=test,full=all_,odd=odd,even=even)

def one(k,skip=0,folder='blind',n=12,**opts):
    out=D/folder;out.mkdir(exist_ok=True)
    dest=out/f'{k}.json'
    if dest.exists():return
    start=time.monotonic()
    lc=clean(k,skip)
    raw=scan(k,lc,**opts)
    res=[]
    for sign in [1,-1]:
        for trial in [q for q in raw if q[-1]==sign][:n]:
            res.append(stats(lc,refine(lc,trial)))
    dest.with_suffix('.tmp').write_text(json.dumps(res,indent=1))
    dest.with_suffix('.tmp').replace(dest)
    print(k,len(res),round(time.monotonic()-start,2),max([r['full'][2] for r in res]+[0]),flush=True)
    return res

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--ids',type=int,nargs='+')
    ap.add_argument('--folder',default='blind')
    ap.add_argument('--skip',type=float,default=0)
    ap.add_argument('--pmin',type=float,default=.7)
    ap.add_argument('--pmax',type=float,default=180)
    ap.add_argument('--drift',type=float,default=.38)
    ap.add_argument('--wait',action='store_true')
    a=ap.parse_args()
    ks=a.ids or selection()
    fn=partial(one,skip=a.skip,folder=a.folder,pmin=a.pmin,pmax=a.pmax,drift=a.drift)
    with ProcessPoolExecutor(a.jobs) as pool:
        futures=[]
        while True:
            ready=[k for k in ks if (D/f'{k}.npz').exists()]
            for k in ready:futures.append(pool.submit(fn,k))
            ks=[k for k in ks if k not in ready]
            if not ks or not a.wait:break
            time.sleep(15)
        for fut in futures:fut.result()
