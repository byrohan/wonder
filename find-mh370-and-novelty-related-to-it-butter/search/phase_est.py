"""Estimate possible line-to-point offset from narrow peaks amid paired texture minima."""
from .sections import *
from scipy.ndimage import maximum_filter1d,minimum_filter1d
from scipy.signal import find_peaks
DEVELOP=(14,15,20,25,35)
def filt(z,m):
    ok=np.isfinite(z)
    a=gaussian_filter1d(np.nan_to_num(z),m/5,axis=-1)
    b=gaussian_filter1d(ok.astype(float),m/5,axis=-1)
    return np.where(b>.5,a/np.maximum(b,.001),np.nan)
def one(z):
    # Contrast in median texture between a 20m core and each flank at 85 to 185m.
    # Favor multiple responses recurring at survey spacing.
    u=filt(z,20);v=filt(z,40)
    cur=[]
    for dist in [85,120,150,185]:
        k=dist//5
        a,b=np.roll(v,k),np.roll(v,-k)
        delta=u-(a+b)*.5-.2*np.abs(a-b)
        cur.append(delta)
    d=np.nan_to_num(np.max(cur,axis=0))
    d[:50]=d[-50:]=0
    d=np.maximum(d,0)
    return np.minimum(d,max(.12,np.quantile(d,.95)*2))
def score(key):
    a=sections(key)
    ds=[]
    for dist in [400,800,1600]:
        t=dist//50
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            z=np.nanmedian(a[4,60-t:60+t,:],axis=0)
            if np.isfinite(z[500:700]).mean()<.65:continue
        d=one(z)
        if d.max()<.015:continue
        ds.append(d/d.max())
    if not ds:return None
    d=np.mean(ds,0);d2=maximum_filter1d(filt(d,25),size=63)
    s=d+.45*(np.roll(d2,-340)+np.roll(d2,340))
    return s,d
def estimate(z):
    s,d=z
    pk=find_peaks(s,distance=90)[0]
    ids=[i for i in pk if abs(X[i])<=1000]
    if not len(ids):return np.nan,0.,0.,np.nan
    ids.sort(key=lambda i:s[i],reverse=True)
    i=ids[0]
    nextpk=s[ids[1]]if len(ids)>1 else 0.
    return X[i],s[i],(s[i]-nextpk)/max(.001,s[i]),X[ids[1]]if nextpk else np.nan
def eligible(c):
    # Contacts with a conventionally aligned track bearing and nonzero range.
    lat=c['lonlat'][1];p=gc()[round(pix(*c['lonlat'])[0])]
    a=(c['HEADING_D']-np.degrees(p[3])+90)%180-90
    return c['RANGE_CONT']>0 and abs(a)<7 and c['FISH_HEIGH']>0 and c['FISH_HEIGH']<250
def verify(devonly=False):
    out=[]
    for c in contacts():
        key='C%02d'%c['id']
        if not eligible(c)or (devonly and c['id'] not in DEVELOP):continue
        q=score(key)
        if q is None:continue
        off,v,margin,alt=estimate(q)
        r=c['RANGE_CONT']
        dif=abs(abs(off)-r)
        out.append(dict(key=key,dev=int(c['id']in DEVELOP),base=c['BLOCK_NO'],measured=r,guess=off,other=alt,score=v,gap=margin,abs_err=dif,
                 smaller_err=min(dif,abs(abs(alt)-r))))
    df=pd.DataFrame(out)
    print(df.round(2).to_string(index=False))
    if not devonly:
        df.to_csv(R/'offset_test.csv',index=False,float_format='%.4f')
        a=df[df.dev==0]
        rng=np.random.default_rng(7968);r=a.measured.values;g=abs(a.guess.values)
        perm=np.stack([rng.permutation(r) for _ in range(20000)])
        for rad in [50,100,150,250]:
            obs=(a.abs_err<=rad).sum()
            vals=(abs(perm-g)<=rad).sum(axis=1)
            print(rad,obs,'of',len(g),'permuted avg',vals.mean(),'>= observed',((vals>=obs).sum()+1)/(len(vals)+1))
        print('median error',np.nanmedian(a.abs_err))
if __name__=='__main__':verify('dev'in sys.argv)
