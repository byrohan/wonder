"""Re-extract separate one-minute Kepler products, without retuning ephemerides."""
from fastdata import short
from report import *

def samples(k,field='SAP_FLUX'):
    files=sorted((D/'short'/str(k)).glob('*.fits'))
    a=[]
    for f in files:
        with fits.open(f) as hd:
            h=hd[1].data
            t=h['TIME'];y=h[field].astype(float)
            ok=np.isfinite(t+y)&((h['SAP_QUALITY']&1130799)==0)
            a.append((t[ok],y[ok]/np.median(y[ok])*1e6-1e6))
    t,y=(np.concatenate(x) for x in zip(*a))
    keep=mask(k,t)
    return t[keep],y[keep]

def sc_events(k,field='SAP_FLUX',outer=3.,trial=None):
    if trial is None:trial=predictions(k,SEEDS[k][0])
    p,e,d=[trial[x] for x in ('period','epoch','duration')]
    t,y=samples(k,field)
    cad=CAD/30
    nt=int(round(d/cad))
    n=np.rint((t-e)/p).astype(int)
    x=t-e-n*p
    good=abs(x)<outer*d
    out=[]
    for cycle in np.unique(n[good]):
        group=good&(n==cycle)
        a=x[group];b=y[group]
        if (abs(a)<.5*d).sum()<nt*.6 or min((a<-.8*d).sum(),(a>.8*d).sum())<.6*nt:continue
        side=abs(a)>.74*d
        for _ in range(3):
            z=b-np.polyval(np.polyfit(a[side],b[side],1),a)
            sig=mad(z[side])
            side=(abs(a)>.74*d)&(abs(z)<5*sig)
        ok=abs(z)<5*sig
        out.append(np.column_stack([a[ok],z[ok],np.full(ok.sum(),sig),np.full(ok.sum(),cycle)]))
    if not out:return None
    return np.vstack(out)

def cluster_depth(data,template):
    t,y,s,n=data.T
    ids=np.unique(n,return_inverse=True)[1]
    w=np.bincount(ids,template**2/s**2)
    a=np.bincount(ids,-y*template/s**2)
    sel=w>0
    w=w[sel];a=a[sel]
    dep=a.sum()/w.sum()
    sig=np.sqrt(max(w.sum(),np.sum((a-dep*w)**2)))/w.sum()
    return np.array([dep,sig,dep/sig,len(w),np.sum(a>0)])

def check(k,field,outer):
    trial=predictions(k,SEEDS[k][0]);d=trial['duration']
    data=sc_events(k,field,outer,trial)
    if data is None:return
    vec=cluster_depth(data,shape(data[:,0],d,CAD/30))
    inside=int(len(np.unique(data[:,3])))
    print(k,field,outer,inside,np.round(vec,2),flush=True)
    return data,vec

def plot(k,data):
    d=predictions(k,SEEDS[k][0])['duration']
    t,y,s,n=data.T
    fig,ax=plt.subplots(figsize=(8,4.6))
    fig.subplots_adjust(left=.12,right=.97,top=.77,bottom=.23)
    edges=np.linspace(-2*d,2*d,25)
    bins=[]
    for l,r in zip(edges[:-1],edges[1:]):
        use=(t>=l)&(t<r)
        v=cluster_depth(data,use.astype(float))
        bins.append([12*(l+r),-v[0],v[1]])
    x,y0,err=np.array(bins).T
    ax.errorbar(x,y0,err,fmt='o',color=INK,capsize=2,ms=4,lw=1)
    ax.axvspan(-12*d,12*d,color=TEAL,alpha=.10)
    ax.axhline(0,color=SLATE,lw=.8)
    ax.tick_params(colors=SLATE,labelsize=9,length=0,pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color='#dfe7eb',lw=.7)
    ax.set_axisbelow(True)
    ax.set_ylabel('Relative brightness (ppm)',color=INK)
    ax.set_xlabel('Hours from predicted midpoint',color=INK,labelpad=8)
    fig.text(.045,.91,'KIC '+str(k)+'    /    One-minute sampling',color=INK,fontsize=17,fontweight='bold')
    fig.text(.045,.835,f'{len(np.unique(n))} events folded at the original search timing. Shading marks the predicted window.',color=SLATE,fontsize=10)
    fig.text(.045,.05,'The two Kepler cadence products share exposures. Error bars use the scatter across events with a photon-noise floor.',fontsize=8.3,color=SLATE)
    fig.savefig(ART/f'{k}-short.png',dpi=150)
    plt.close(fig)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='*',type=int)
    for k in ap.parse_args().ids or SEEDS:
        short(k)
        for field in ['SAP_FLUX','PDCSAP_FLUX']:
            for outer in [3.,2.,4.]:
                result=check(k,field,outer)
                if result and outer==3. and field=='SAP_FLUX':plot(k,result[0])
