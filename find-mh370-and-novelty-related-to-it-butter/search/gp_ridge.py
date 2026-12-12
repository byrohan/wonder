"""Cross-check the GP planned line with an intensity texture ridge at the expected nadir."""
from .zinspect import *
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
def smooth(a,k):
    w=gaussian_filter1d(np.isfinite(a).astype(float),k)
    return np.where(w>=.5,gaussian_filter1d(np.nan_to_num(a),k)/np.maximum(.01,w),np.nan)
def ridge(m,t,pos,window=1250,limit=300):
    mask=abs(BINS-t)<=window
    cols=abs(V-pos)<=750
    cross=V[cols]-pos
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        v=np.nanmedian(m['cross'][mask][:,cols],axis=0)
        u=np.nanmedian(m['along'][mask][:,cols],axis=0)
    # Seek narrow change between two low-texture flanks.
    s=smooth(v+.5*u,1.3)
    z=smooth(v+.5*u,2.2)
    X=[]
    for i in (7,10,13):
        X.append(s-np.maximum(np.roll(z,i),np.roll(z,-i)))
    q=np.median(X,0)
    ok=(abs(cross)<=limit)&np.isfinite(q)
    if not ok.any():return np.nan,np.nan
    i=np.argmax(np.where(ok,q,-np.inf))
    return cross[i],q[i]
def run():
    m=read()
    obs=[]
    for w in [500,1250,2500]:
        for limit in [150,300,500]:
            for r in table().itertuples():
                if not np.isfinite(r.line_error):continue
                shift,sig=ridge(m,r.along,r.plan,w,limit)
                obs.append(dict(key=r.key,line=r.line,window=w,limit=limit,nominal=r.projected,range=r.signed_m,offset=r.line_error,ridge=shift,score=sig,delta=abs(r.line_error-shift)))
    z=pd.DataFrame(obs);z.to_csv(R/'gp_ridge_test.csv',index=False,float_format='%.5f')
    print(z[(z.window==1250)&(z.limit==300)][['key','offset','ridge','score','delta']].round(1).to_string(index=False))
    print(z.groupby(['window','limit']).delta.agg(['count','median',lambda a:(a<100).sum()]).round(2))
    print('zero offset',abs(table().line_error).median(),(abs(table().line_error)<100).sum())
    out=[]
    for line in [11,13,15]:
        for km in range(40,154):
            for window in [500,1250,2500]:
                shift,sig=ridge(m,km*1000+500,posline(line),window)
                out.append(dict(line=line,chain_km=km+.5,window=window,ridge=shift,score=sig))
    df=pd.DataFrame(out)
    df.to_csv(R/'gp_ridge.csv',index=False,float_format='%.5f')
    s=df[(df.chain_km.between(111,121))&(df.window==1250)]
    print(s.pivot(index='chain_km',columns='line',values=['ridge','score']).round(2).to_string())
    print(df.groupby(['line','window']).agg({'score':'median','ridge':['min','median','max']}))
if __name__=='__main__':run()
