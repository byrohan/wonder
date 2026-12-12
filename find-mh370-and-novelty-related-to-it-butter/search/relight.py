"""Test alternation of the sonar intensity–slope relation as a directional clue."""
from .test_offset import hidden,estimate,score,eligible
from .stripes import *
from scipy.ndimage import gaussian_filter,map_coordinates
import warnings
CACHE=D/'lit';CACHE.mkdir(exist_ok=True)
POS=np.arange(-3000.,3000.,25.)+12.5
def terrain(lon,lat):
    y,x=pix(lon,lat)
    row=gc()[round(y)]
    theta=row[3]
    cross=POS[None,:];along=-POS[:,None]
    xx=np.cos(theta)*cross+np.sin(theta)*along
    yy=-np.sin(theta)*cross+np.cos(theta)*along
    ll=local(lon,lat).transform(xx,yy,direction=TransformDirection.INVERSE)
    yy,xx=pix(*ll)
    h=map_coordinates(dem(),[yy,xx],order=1,output=float)
    return h
def make(key,lon,lat,name,layers=None):
    dst=CACHE/(key+'.npz')
    if dst.exists():return
    path=TILES/(key+'.npy')
    assert path.exists() or layers is not None
    if not path.exists():np.save(path,extract(lon,lat,layers[name]))
    h=terrain(lon,lat)
    img=np.load(path)
    a=img.reshape(240,5,240,5).astype(float)
    b=a.mean(axis=(1,3))
    b[np.min(a,axis=(1,3))<1]=np.nan
    np.savez_compressed(dst,h=h.astype('f4'),val=b.astype('f4'))
def data(key):
    with np.load(CACHE/(key+'.npz')) as d:return d['h'].astype(float),d['val'].astype(float)
def standardized(x,mask,sd=18):
    valid=np.isfinite(x)&mask
    def smooth(u):return gaussian_filter(u,(sd,sd/2))
    weight=smooth(valid.astype(float))
    v=np.where(valid,x,0.)
    mu=smooth(v)/np.maximum(.01,weight)
    spread=np.sqrt(np.maximum(1.e-10,smooth(v*v)/np.maximum(.01,weight)-mu**2))
    return np.where((weight>=.5)&valid,np.clip((x-mu)/spread,-2.,2.),np.nan)
def package(key,span=2500,exclude=400,sd=18):
    h,val=data(key)
    a,b=np.gradient(h,25.)
    ok=np.isfinite(val)&np.isfinite(a+b)
    q=standardized(val,ok,sd)
    slopes=[standardized(d,ok,sd)for d in (b,-a)]
    use=(abs(POS)<=span)&(abs(POS)>exclude)
    return q,slopes,use
def estimate_phase(pkg,spacing=1700):
    q,slopes,use=pkg
    v=use[:,None]&np.isfinite(q)&np.isfinite(slopes[0]+slopes[1])
    z=np.exp(2j*np.pi*POS/spacing)
    out=dict(coverage=v.sum()/(len(POS)*use.sum()))
    for name,r in zip(('across','along'),slopes):
        for k,sub in [('all',v),('first',v&(POS<0)[:,None]),('last',v&(POS>0)[:,None])]:
            den=np.sqrt((q[sub]**2).sum()*(r[sub]**2).sum())
            if not den>0 or sub.sum()<800:
                c=np.nan+1j*np.nan
            else:c=(np.where(sub,q*r,0.).sum(0)@z)/den
            # sin(2*pi*(cross-centre)/period) coheres with positive light on a rising face.
            t=c/1j
            out[name+'_'+k+'_amp']=abs(t)
            out[name+'_'+k+'_loc']=np.angle(t)*spacing/(2*np.pi)
    return out
def circular(a,p=1700):return (a+p/2)%p-p/2
def known():
    ids=pd.read_csv(R/'offset_test.csv')
    signs=pd.read_csv(R/'offset_signs.csv')
    top=ids.merge(signs[['key','right_range','opposite_range']],on='key',how='left')
    top['nom_sign']=np.where((top.right_range==0)&(top.opposite_range>0),np.sign(top.guess),
                             np.where((top.right_range>0)&(top.opposite_range==0),-np.sign(top.guess),np.nan))
    top['nom']=top.nom_sign*top.measured
    return top
def evaluate(q):
    z=q.merge(known(),on='key')
    print(z[['key','nom','measured','guess','ind','across_all_loc','across_all_amp','along_all_amp','coverage']].round(2).to_string(index=False))
    z=z[z.coverage>.5].copy()
    for k in ('across','along'):
        m=z[k+'_all_loc']
        for sign in [1,-1]:
            r=circular(m+(sign<0)*850)
            print(k,sign,len(z),'vs nominal',np.round(abs(circular(r-z.nom)).median(),1),'vs hidden',np.round(abs(circular(r-z.ind)).median(),1),'range',np.round(abs(abs(r)-z.measured).median(),1),'100 hits',(abs(abs(r)-z.measured)<=100).sum())
def one(key):
    a=hidden(key)[2]
    return dict(key=key,ind=a,**estimate_phase(package(key)))
def main():
    out=[]
    for key,lon,lat,name in samples():
        if not key.startswith('C')and key!='S':continue
        make(key,lon,lat,name)
        out.append(one(key))
    q=pd.DataFrame(out)
    q.to_csv(D/'lit_contacts.csv',index=False,float_format='%.7f')
    evaluate(q)
    print(q[q.key=='S'].round(2).T)
if __name__=='__main__':main()
