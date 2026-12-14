"""Second Kepler pass: inverse-noise spectral weighting, full mission.

Discovery only. This reuses all the data and is not an independent validation.
"""
from transit import *
from scipy.signal import welch
from scipy.ndimage import gaussian_filter1d
from scipy.fft import rfft,irfft,rfftfreq

def spectrum(lc,shuffle=None):
    t,y,s,val=lc
    use=s>0
    if use.sum()<8000:return t,y,s,np.zeros(len(t),bool)
    z=np.zeros(len(t))
    z[use]=y[use]/s[use]
    # Interpolate small gaps during filtering. Taper to zero inside long gaps.
    i=np.arange(len(t))
    filled=np.interp(i,i[use],np.clip(z[use],-4.,4.))
    distance=np.minimum(i-np.maximum.accumulate(np.where(use,i,-1000)),
                        np.minimum.accumulate(np.where(use,i,len(i)+1000)[::-1])[::-1]-i)
    filled*=np.clip(1.-distance/18,0,1)
    freq,power=welch(filled,fs=1.,nperseg=768,noverlap=384,average='median')
    spectrum=gaussian_filter1d(np.log(np.maximum(power,1.e-10)),1.25)
    base=np.median(spectrum[160:])
    response=np.minimum(1.12,np.exp(base-spectrum))
    response[:3]=0.
    pad=512
    v=np.pad(filled,pad)
    filt=np.interp(rfftfreq(len(v)),freq,response)
    corrected=irfft(rfft(v)*filt,n=len(v))[pad:-pad]
    corrected[~use]=0
    sig=mad(corrected[use])
    zz=corrected/max(1.e-4,sig)
    # Prevent a few large, unmodelled outliers from driving the sum.
    zz=np.clip(zz,-4.5,4.5)
    if shuffle is not None:
        rng=np.random.default_rng(shuffle)
        ids=(i//128)
        zz*=rng.choice([-1.,1.],size=ids.max()+1)[ids]
    return t,zz*s,s,np.zeros(len(t),bool)

def local_score(lc,r):
    t,y,s,_=lc
    p,e,d,_,sign=r
    n=np.round((t-e)/p).astype(int)
    dt=abs(t-(e+n*p))
    ok=(s>0)&(dt<d*2.4)
    n=n[ok];n-=n.min()
    dt=dt[ok]
    dep=-sign*y[ok]
    w=s[ok]**-2
    inside=(dt<.5*d)
    outer=(dt>.78*d)
    def sums(v):return np.bincount(n,v)
    a=sums(inside*w);b=sums(outer*w)
    d0=sums(inside*w*dep)/np.maximum(a,1e-30)-sums(outer*w*dep)/np.maximum(b,1e-30)
    good=(sums(inside)>=.55*d/CAD)&(sums(outer)>=1.2*d/CAD)
    if good.sum()<3:return [0]*5
    w=a[good]*b[good]/(a[good]+b[good])
    depth=np.average(d0[good],weights=w)
    sig=np.sqrt(max(w.sum(),np.sum((w*(d0[good]-depth))**2)))/w.sum()
    return [round(depth,2),round(sig,2),round(depth/sig,3),int((d0[good]>0).sum()),int(good.sum())]

def run_one(k,folder='spectral',drift=.235,seed=None,skip=0,pmin=.9,pmax=125):
    root=D/folder;root.mkdir(exist_ok=True)
    out=root/f'{k}.json'
    if out.exists():return
    st=time.monotonic()
    original=clean(k,skip=skip)
    lc=spectrum(original,shuffle=seed)
    rows=[]
    for raw in scan(k,lc,pmin,pmax,drift):
        fit=refine(lc,raw)
        row=stats(lc,fit)
        if seed is None:row['local']=local_score(original,fit)
        rows.append(row)
    out.with_suffix('.tmp').write_text(json.dumps(rows))
    out.with_suffix('.tmp').replace(out)
    print(k,len(rows),round(time.monotonic()-st,1),
          [(round(rows[j]['period'],5),rows[j]['grid'],rows[j]['full'][2],rows[j].get('local',[0]*3)[2]) for j in (0,12) if j<len(rows)],flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=5)
    ap.add_argument('--ids',type=int,nargs='+')
    ap.add_argument('--folder',default='spectral')
    ap.add_argument('--seed',type=int)
    ap.add_argument('--skip',type=float,default=0)
    ap.add_argument('--drift',type=float,default=.235)
    ap.add_argument('--pmin',type=float,default=.9)
    ap.add_argument('--pmax',type=float,default=125.)
    args=ap.parse_args()
    targets=args.ids or selection()
    fn=partial(run_one,folder=args.folder,seed=args.seed,skip=args.skip,drift=args.drift,pmin=args.pmin,pmax=args.pmax)
    with ProcessPoolExecutor(args.jobs) as pool:
        list(pool.map(fn,[k for k in targets if (D/f'{k}.npz').exists()]))
