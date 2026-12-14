"""Approximate Kepler difference-image localization with two positive controls.

The signal position is measured relative to each quarter's bright source.
Compare candidate, known transits and the hypothesis of an eclipsing neighbor.
"""
from physical import *
from pixeldata import pixels
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import minimize
from functools import lru_cache

@lru_cache(None)
def prfs(module,output):
    name=f'kplr{module:02d}.{output}_2011265_prf.fits'
    root=D/'prf';root.mkdir(exist_ok=True)
    path=root/name
    if not path.exists():
        print('obtaining',name,flush=True)
        path.write_bytes(get('https://archive.stsci.edu/missions/kepler/fpc/prf/'+name))
        time.sleep(1.)
    with fits.open(path) as hd:
        return [(h.header['CRVAL1P'],h.header['CRVAL2P'],h.data.copy()) for h in hd[1:]]

def geometry(hd):
    hdr=hd[2].header
    cx=hdr['CRPIX1']-1;cy=hdr['CRPIX2']-1
    x0=hdr['CRVAL1P']+cx;y0=hdr['CRVAL2P']+cy
    wcs=np.diag([hdr['CDELT1']*3600,hdr['CDELT2']*3600])@np.array([[hdr['PC1_1'],hdr['PC1_2']],[hdr['PC2_1'],hdr['PC2_2']]])
    cal=prfs(hd[0].header['MODULE'],hd[0].header['OUTPUT'])
    # Inverse distance interpolated oversampled detector response.
    weights=np.array([1/max(np.hypot(x-x0,y-y0),.01) for x,y,r in cal])
    prf=sum(v*r for v,(x,y,r) in zip(weights/weights.sum(),cal))
    prf=gaussian_filter(np.nan_to_num(prf.astype(float)),1.5)
    prf/=prf.sum()*.02**2
    yy,xx=np.indices(hd[2].data.shape)
    a=hd[1].data
    img=a['FLUX'].astype(float)
    good=(hd[2].data>0)&(np.isfinite(img).mean(axis=0)>.75)
    xx=xx[good];yy=yy[good]
    valid=(a['QUALITY']==0)&np.isfinite(a['TIME'])&np.isfinite(img[:,good]).all(axis=1)
    t=a['TIME'][valid].copy();f=img[valid][:,good]
    med=np.median(f,axis=0)
    def response(xy):
        x,y=xy
        return map_coordinates(prf,[274.5+50*(yy-y),274.5+50*(xx-x)],order=1,mode='constant')
    def residual(z):
        return response(z[:2])*z[2]+z[3]-med/med.sum()
    fit=least_squares(residual,[cx,cy,1.,0.],bounds=([cx-1,cy-1,.5,-.05],[cx+1,cy+1,2,.05]))
    center=fit.x[:2];scale=fit.x[2]*med.sum()
    inv=np.linalg.inv(wcs)
    def model(skyoff):
        return response(center+inv@skyoff)
    return t,f/scale*1e6,model,float(np.linalg.norm(fit.fun)/np.linalg.norm(med/med.sum()))

def diffs(t,f,centers,d):
    # Event-wise use exactly the same three windows as the strict SAP check.
    a,b,c,e,h,j=np.searchsorted(t,centers[None,:]+np.array([-2,-.72,-.5,.5,.72,2])[:,None]*d)
    ok=((b-a)>=max(1,.40*d/CAD))&((j-h)>=max(1,.40*d/CAD))&((e-c)>=max(1,.55*d/CAD))
    def means(x):
        sums=np.vstack([np.zeros((1,x.shape[1])),np.cumsum(x,axis=0)])
        return [(sums[r[ok]]-sums[l[ok]])/(r[ok]-l[ok])[:,None] for l,r in [(a,b),(c,e),(h,j)]]
    tl,tm,tr=means(t[:,None])
    fl,fm,fr=means(f)
    return fl+(fr-fl)*(tm-tl)/(tr-tl)-fm,centers[ok]

def measurements(k,trials):
    root=pixels(k)
    by_trial={name:[] for name in trials}
    for file in sorted(root.glob('*.gz')):
        with fits.open(file) as hd:
            quarter=hd[0].header['QUARTER']
            if quarter==0:continue
            t,f,model,prf_err=geometry(hd)
        for name,(p,e,d,skip) in trials.items():
            use=mask(k,t,skip=skip)
            if use.sum()<200:continue
            centers=e+np.arange(np.ceil((t.min()-e)/p),np.floor((t.max()-e)/p)+1)*p
            images,centers=diffs(t[use],f[use],centers,d)
            if not len(images):continue
            other=use&(abs(phase(t,p,e))>2.6*d)
            ref,_=diffs(t[use],f[use],t[other][::2],d)
            if len(ref)<65:continue
            med=np.median(ref,axis=0)
            scatter=1.4826*np.median(abs(ref-med),axis=0)
            ref=ref[(np.max(np.abs(ref-med)/np.maximum(scatter,1.e-9),axis=1)<6)]
            if len(ref)<45:continue
            cov=np.cov(ref.T)
            cov=.62*cov+.38*np.diag(cov.diagonal())
            ivar=np.linalg.pinv(cov)
            for image,center in zip(images,centers):
                by_trial[name].append((quarter,image,ivar,model,center,prf_err))
    return by_trial

def profile(meas,offset):
    numerator=0.;weight=0.
    for q,v,iv,m,ctr,prferr in meas:
        p=m(np.asarray(offset))
        numerator+=p@iv@v
        weight+=p@iv@p
    return numerator/weight,weight**-.5,max(numerator,0.)**2/weight

def localize(meas,stars):
    def loss(pos):return -profile(meas,pos)[2]
    zero=np.zeros(2)
    center=profile(meas,zero)
    fit=minimize(loss,zero,method='Nelder-Mead',options={'initial_simplex':[[0,0],[.4,0],[0,.4]]})
    best=profile(meas,fit.x)
    offsets=[]
    for star in stars[1:]:
        xy=np.array([star[x]-stars[0][x] for x in ['east','north']])
        if np.linalg.norm(xy)>10:continue
        offsets.append((star['id'],xy.tolist(),star['g'],profile(meas,xy)[2],np.linalg.norm(xy)))
    leave=[]
    for q in sorted(set(x[0] for x in meas)):
        subset=[x for x in meas if x[0]!=q]
        leave.append(profile(subset,zero)[0])
    return dict(n=len(meas),center=center,fit=best,offset=fit.x.tolist(),neighbors=offsets,
                leave_one_quarter_out=[min(leave),max(leave)],median_prf_fractional_error=np.median([x[-1] for x in meas]))

def templates(k):
    r=json.load(open(D/f'fit{k}.json'))
    trial={'signal':(r['period'],r['epoch'],r['duration'],0.)}
    for x in groups()[k]['arch']:
        if not x['Kepler-ID']:continue
        p=num(x['Period'])
        trial[x['Kepler-ID']]=(p,num(x['Epoch'])+67.,num(x['tdur'])/24.,p)
    return trial

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='+',type=int)
    for k in ap.parse_args().ids:
        stars=gaia(k)
        all_meas=measurements(k,templates(k))
        for label,meas in all_meas.items():
            res=localize(meas,stars)
            print(k,label,json.dumps(res),flush=True)
