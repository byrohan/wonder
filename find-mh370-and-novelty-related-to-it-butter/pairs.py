"""Compare identifiers without assuming any permutation corrects the archive."""
import numpy as np
from scipy.signal import correlate
from lepas import pack,tab,CASES,isotope
from evidence import export
from warp import dtw

def lag(x,kmin=1000,kmax=20000):
    # Pearson at every lag using paired endpoints only. Inf -> median for this diagnostic.
    x=x.copy()
    x[~np.isfinite(x)]=np.median(x[np.isfinite(x)])
    x-=x.mean()
    n=len(x)
    u=np.r_[0,x.cumsum()]
    v=np.r_[0,(x*x).cumsum()]
    k=np.arange(kmin,kmax+1)
    p=correlate(x,x,method='fft')[n-1+k]
    lo,hi=u[n-k],u[-1]-u[k]
    return k,(p-lo*hi/(n-k))/np.sqrt((v[n-k]-lo**2/(n-k))*(v[-1]-v[k]-hi**2/(n-k)))

def group(x,y,idx):
    ok=np.isfinite(x+y)
    p,q=x[ok],y[ok]
    _,g=np.unique(idx[ok],return_inverse=True)
    def residual(t):
        return t-(np.bincount(g,t)/np.bincount(g))[g]
    def corr(a,b):return round(float(np.corrcoef(a,b)[0,1]),6)
    # Within each repeated launch, rotate only valid members by one record.
    a,b=residual(p),residual(q)
    order=np.argsort(g,kind='stable')
    first=np.flatnonzero(np.r_[True,np.diff(g[order])!=0])
    shifted=np.roll(order,1)
    shifted[first]=order[np.r_[first[1:]-1,len(order)-1]]
    return dict(n=int(ok.sum()),correlation=corr(p,q),within=corr(a,b),rotated=corr(a[order],b[shifted]),median=round(float(np.median(p)),5),median_abs_diff=round(float(np.median(abs(p-q))),5))

def run():
    s={k:tab(k)for k in CASES}
    out,peaks=[],[]
    u=isotope()[1].temp.to_numpy()
    for key in CASES:
        a=pack(key)
        start=a[:,0,:2]
        uniq,idx=np.unique(start,axis=0,return_inverse=True)
        p=len(uniq)
        k,v=lag(s[key])
        peak=k[v.argmax()]
        row=dict(case=key,unique=p,fraction_repeated=float((idx[p:]==idx[:-p]).mean()),
                 score_peak=int(peak),score_r=round(v.max(),6),at_own=round(v[p-k[0]],6),
                 infinite=int(np.isinf(s[key]).sum()), top3_lags=" ".join(map(str,k[np.argsort(v)[-3:][::-1]])), r5650=round(v[5650-1000],6), r6534=round(v[6534-1000],6))
        print(row,flush=True)
        peaks.append(row)
        x=a[:,:,2].astype(float)
        n=CASES[key]+1
        y=np.interp(np.linspace(0,154,n),np.arange(155),u)
        for mode,t,h,r in [('midnight',x[:,::2],y,3),('noon',x[:,1::2],y[:-1],3),
                          ('mean',(x[:,:-1:2]+x[:,1::2])/2,y[:-1],3),
                          ('both',x,np.interp(np.linspace(0,154,x.shape[1]),np.arange(155),u),6),
                          ('different_lengths',x[:,::2],u,3),
                          ('unrestricted',x[:,::2],y,n),
                          ('raw12_vs_daily',x,u,3)]:
            w=dtw(t,h,r)
            for name,z in s.items():
                row=dict(trajectories=key,scores=name,variant=mode,**group(w,z,idx))
                out.append(row)
                if mode=='midnight':print(row,flush=True)
    export('pairings',out)
    export('repeats',peaks)
if __name__=='__main__':run()
