"""Check whether a pair of transitions can improve on the nominal GP grid."""
from .gp_ridge import *
def paired(m,t,pos,window=1250,limit=500):
    a=abs(BINS-t)<=window
    if not a.sum():return np.nan,np.nan,np.nan
    c=abs(V-pos)<=1000
    if c.sum()<190:return np.nan,np.nan,np.nan
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        scale=np.log1p(np.nanmedian((m['cross'][a][:,c]+m['along'][a][:,c]),axis=0))
    r=V[c]-pos
    v=smooth(scale,1.)
    best=-1e8;winner=(np.nan,np.nan,np.nan)
    for n in range(13,21):
        def at(x):return np.roll(v,int(x))
        left=at(n)-at(n-5);right=at(-n)-at(-n+5)
        mid=v-.5*(at(7)+at(-7))
        strength=np.minimum(left,right)+.5*mid+.2*(left+right)
        strength[abs(r)>limit]=np.nan
        if not np.isfinite(strength).any():continue
        j=np.nanargmax(strength)
        if strength[j]>best:
            best=strength[j]
            winner=(r[j],best,n*10)
    return winner
def calc():
    m=read()
    obs=[];out=[]
    for w in [500,1250,2500]:
        for r in table().itertuples():
            if not np.isfinite(r.line_error):continue
            shift,sig,half=paired(m,r.along,r.plan,w)
            obs.append(dict(key=r.key,line=r.line,window=w,nominal=r.projected,range=r.signed_m,offset=r.line_error,ridge=shift,score=sig,halfwidth=half,delta=abs(r.line_error-shift)))
        for line in [11,13,15]:
            for km in range(40,154):
                shift,sig,half=paired(m,km*1000+500,posline(line),w)
                out.append(dict(line=line,chain_km=km+.5,window=w,ridge=shift,score=sig,halfwidth=half))
    z=pd.DataFrame(obs)
    z.to_csv(R/'gp_mid_test.csv',index=False,float_format='%.5f')
    print(z[z.window==1250][['key','offset','ridge','score','halfwidth','delta']].round(2).to_string(index=False))
    print(z.groupby('window').delta.agg(['count','median',lambda a:(a<100).sum()]).round(2))
    df=pd.DataFrame(out);df.to_csv(R/'gp_mid.csv',index=False,float_format='%.4f')
    s=df[(df.chain_km.between(111,121))&(df.window==1250)]
    print(s.pivot(index='chain_km',columns='line',values=['ridge','score','halfwidth']).round(2).to_string())
if __name__=='__main__':calc()
