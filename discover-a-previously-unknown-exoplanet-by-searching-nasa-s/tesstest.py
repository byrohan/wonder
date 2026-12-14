"""A strictly predictive TESS test. Do not optimize phase, period or duration."""
from physical import *
from future import fetch_tess
from vet import contrasts

def tessstat(k,field='PDCSAP_FLUX',outer=2.0,mask_known=True):
    tic=SEEDS[k][1]
    filenames=sorted((D/'tess').glob(f'*-{tic:016d}-*_lc.fits'))
    trial=json.load((D/f'fit{k}.json').open())
    p,e,d=[trial[x] for x in ('period','epoch','duration')]
    events=[]
    for f in filenames:
        with fits.open(f) as h:
            sector=h[0].header['SECTOR']
            a=h[1].data
            assert h[1].header['BJDREFI']==2457000
            t=a['TIME'].astype(float)+2167.
            y=a[field].astype(float)
            ok=np.isfinite(t+y)&(a['QUALITY']==0)
            if mask_known:ok&=mask(k,t,scale=1.2)
            t=t[ok];y=y[ok]
            y=(y/np.median(y)-1)*1.e6
        cadence=120/86400
        n=np.arange(np.ceil((t.min()-e)/p),np.floor((t.max()-e)/p)+1)
        if len(n)==0:continue
        for cycle in n:
            center=e+p*cycle
            # Center and off-time comparisons within this sector only.
            tt=np.r_[center,t[::5]]
            a,b,c,j,f1,g=np.searchsorted(t,tt[None,:]+np.array([-outer,-.72,-.5,.5,.72,outer])[:,None]*d)
            use=(b-a>.5*d/cadence)&(g-f1>.5*d/cadence)&(j-c>.7*d/cadence)
            val,qs=contrasts((t,y,np.full(len(t),1)),d,tt,outer)
            use&=np.isfinite(val)
            if not use[0]:
                events.append((int(sector),center-2167.,int(j[0]-c[0]),None,None))
                continue
            off=use&(abs(tt-center)>d*2.8)
            events.append((int(sector),center-2167.,int(j[0]-c[0]),val[0],mad(val[off])))
    active=np.array([x[3:] for x in events if x[3] is not None])
    if not len(active):return events,None
    wt=active[:,1]**(-2)
    depth=np.average(active[:,0],weights=wt)
    sigma=1./np.sqrt(wt.sum())
    return events,(depth,sigma,depth/sigma)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='*',type=int)
    for k in ap.parse_args().ids or SEEDS:
        for field in ('PDCSAP_FLUX','SAP_FLUX'):
            events,result=tessstat(k,field)
            print(k,field,json.dumps(result))
            if field=='PDCSAP_FLUX':print(json.dumps(events))
