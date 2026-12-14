"""Test the externally specified R11 ephemeris on SPOC target pixels."""
import re
from tesspixels import *
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares,minimize
from transit import phase,mad
from physical import shape
from functools import lru_cache

EPHEM={'short':(9.99498949,4187.93096,5.54/24),'long':(28.896302,1398.395589,7.71/24)}
CAT=D/'tesspixels'

def getprf(hd):
    hdr=hd[0].header
    sec=hdr['SECTOR'];cam=hdr['CAMERA'];ccd=hdr['CCD']
    root=f'https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s000{1 if sec<4 else 4}/cam{cam}_ccd{ccd}/'
    p=CAT/f'cal{sec}.npz'
    if not p.exists():
        page=get(root).decode()
        hdr=hd[2].header
        r=hdr['CRVAL2P']+hdr['CRPIX2']-1
        c=hdr['CRVAL1P']+hdr['CRPIX1']-1
        rows=re.findall('href="(tess[0-9]+-prf-[0-9]-[0-9]-row([0-9]+)-col([0-9]+).fits)"',page)
        def weights(v,x):
            u=sorted(set(v))
            high=min(len(u)-1,max(1,np.searchsorted(u,x)))
            a=u[high-1];b=u[high];frac=np.clip((x-a)/(b-a),0,1)
            return {a:1-frac,b:frac}
        rr=weights([int(a) for _,a,b in rows],r)
        cc=weights([int(b) for _,a,b in rows],c)
        values=[]
        for filename,a,b in rows:
            weight=rr.get(int(a),0.)*cc.get(int(b),0.)
            if weight>0:
                time.sleep(.55)
                im=fits.getdata(io.BytesIO(get(root+filename)),0)
                values.append(weight*im)
        arr=np.sum(values,axis=0)
        assert arr.shape==(117,117)
        np.savez(p,prf=arr)
    return np.load(p)['prf']

def gaia_offsets():
    req={'service':'Mast.Catalogs.GaiaDR3.Cone','params':{'ra':35.98821,'dec':-34.10944,'radius':.03},'format':'json','pagesize':1000,'page':1}
    path=D/'toi_gaia.json'
    if not path.exists():path.write_bytes(get('https://mast.stsci.edu/api/v0/invoke?'+urlencode({'request':json.dumps(req)})))
    stars={s['source_id']:s for s in json.loads(path.read_text())['data']}
    t=stars[4967249906845494144]
    s=stars[4967249906843757568]
    return (np.array([(s['ra']-t['ra'])*np.cos(np.deg2rad(t['dec'])),s['dec']-t['dec']])*3600,
           np.array([s['pmra']-t['pmra'],s['pmdec']-t['pmdec']])*.001)

def sector(file):
    with fits.open(file) as hd:
        sec=hd[0].header['SECTOR'];a=hd[1].data
        h=hd[2].header
        ref=np.array([h['CRPIX1']-1,h['CRPIX2']-1])
        wcs=3600*np.diag([h['CDELT1'],h['CDELT2']])@np.array([[h['PC1_1'],h['PC1_2']],[h['PC2_1'],h['PC2_2']]])
        y,x=np.indices(hd[2].data.shape)
        pix=np.hypot(x-ref[0],y-ref[1])<2.85
        ap=(hd[2].data[pix]&2)>0
        x=x[pix];y=y[pix]
        keep=(a['QUALITY']==0)&np.isfinite(a['TIME']+a['POS_CORR1']+a['POS_CORR2'])&np.isfinite(a['FLUX'][:,pix]).all(axis=1)
        t=a['TIME'][keep]
        pos=np.column_stack((a['POS_CORR1'][keep],a['POS_CORR2'][keep])).astype(float)
        flux=a['FLUX'][keep][:,pix].astype(float)
        median=np.median(flux,axis=0)
        cal=getprf(hd).astype(float)
    def prf(c):
        return map_coordinates(cal,[58+9*(y-c[1]),58+9*(x-c[0])],order=3)
    center=least_squares(lambda v:prf(v[:2])*v[2]+v[3]-median/median.sum(),[*ref,1.,0.]).x[:2]
    def normprf(c):
        v=prf(c)
        return v/v.sum()
    target=normprf(center)
    obs=median/median.sum()
    inv=np.linalg.inv(wcs)
    def model(off):
        # Use measured central template, calibrated PRF only for the spatial change.
        return obs+normprf(center+inv@off)-target
    offset,rate=gaia_offsets()
    off=offset+rate*((np.mean(t)+2457000-2457388.5)/365.25)
    return sec,t,pos,(flux-median)/median.sum()*1e6,model,off,ap,obs,np.linalg.norm(target-obs)/np.linalg.norm(obs)

def extract(t,pos,f,e,d,mode):
    start,end=np.searchsorted(t,[e-2.25*d,e+2.25*d])
    sl=slice(start,end)
    dt=t[sl]-e
    if min((dt<-.65*d).sum(),(dt>.65*d).sum(),(abs(dt)<.5*d).sum())<.5*d*720:return
    x,y=(pos[sl]-np.median(pos[sl],axis=0)).T
    cols=[dt*0+1,dt/d]
    if mode>=1:cols.extend([x,y])
    if mode>=2:cols.extend([x*x,x*y,y*y])
    A=np.column_stack(cols)
    tr=shape(dt,d,1/720)
    # Residualize transit template against the same local baseline model per pixel.
    z=tr-A@np.linalg.lstsq(A,tr,rcond=None)[0]
    if z@z < d*720*.2:return
    return -(z@f[sl])/(z@z)

def windows(data,kind='short',mode=1):
    sec,t,pos,f,model,off,ap,obs,err=data
    p,e,d=EPHEM[kind]
    p2,e2,d2=EPHEM['long' if kind=='short' else 'short']
    mask=abs(phase(t,p2,e2))>d2*.74
    t=t[mask];pos=pos[mask];f=f[mask]
    centers=e+np.arange(np.ceil((t[0]-e)/p),np.floor((t[-1]-e)/p)+1)*p
    centers=centers[abs(phase(centers,p2,e2))>(d+d2)*.75]
    def image(t0):return extract(t,pos,f,t0,d,mode)
    events=[(c,image(c)) for c in centers]
    events=[(c,v) for c,v in events if v is not None]
    if not events:return []
    control=np.arange(t.min()+d,t.max()-d,d/3)
    ref=[image(c) for c in control if abs(phase(c,p,e))>d*2.9]
    ref=np.array([x for x in ref if x is not None])
    med=np.median(ref,axis=0)
    scale=np.median(abs(ref-med),axis=0)*1.4826
    ok=np.max(abs(ref-med)/scale,axis=1)<5.5
    cov=np.cov(ref[ok].T)
    cov=.9*cov+.1*np.diag(cov.diagonal())
    iv=np.linalg.pinv(cov)
    return [(sec,c,model,off,v,iv,v[ap].sum()/obs[ap].sum(),mad(ref[:,ap].sum(axis=1))/obs[ap].sum()) for c,v in events]

def profile(events,xy=None):
    num=den=0.
    for sec,c,model,off,v,iv,ap,err in events:
        m=model(off if xy is None else xy)
        num+=m@iv@v;den+=m@iv@m
    return [num/den,den**-.5,max(0,num)**2/den]
def estimate(events):
    center=profile(events,[0,0]);other=profile(events)
    loc=minimize(lambda x:-profile(events,x)[2],[0.,0.],method='Nelder-Mead',options={'initial_simplex':[[0.,0.],[.5,0.],[0.,.5]]})
    return np.round([len(events),*center,*other,*loc.x,-loc.fun],2)
if __name__=='__main__':
    fetch_tp(TIC)
    data=[]
    for f in sorted(CAT.glob(f'*-{TIC:016d}-*_tp.fits')):
        row=sector(f);data.append(row)
        print('sector',row[0],'PRF error',round(row[-1],3),'neighbor',np.round(row[5],2),flush=True)
    for kind in EPHEM:
        for mode in range(3):
            ev=[v for s in data for v in windows(s,kind,mode)]
            print(kind,mode,estimate(ev),flush=True)
            if mode==1:
                for v in ev:print('event',v[0],round(v[1],4),np.round(profile([v],[0.,0.])[:2],1),round(v[-2],1))
                for g in [0,1]:print('parity',g,estimate([v for v in ev if round((v[1]-EPHEM[kind][1])/EPHEM[kind][0])%2==g]))
