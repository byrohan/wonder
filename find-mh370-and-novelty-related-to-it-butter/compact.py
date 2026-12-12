"""Rank compact lights, assess proximity to independent hourly ship data."""
from beacon import *
from shipcheck import candidates,images
def lights(day,tile='28_59',n=12):
    a=np.array(Image.open(png(day,tile)).convert('RGBA'),float)
    v=a[:,:,0]
    delta=gaussian_filter(v,.55)-gaussian_filter(v,2.2)
    norm=gaussian_filter(abs(delta).clip(max=20),10)+3
    score=delta/norm
    bad=maximum_filter(a[:,:,3]<255,size=19)
    score[bad]=-np.inf
    score[:6,:]=score[-6:,:]=score[:,:6]=score[:,-6:]=-np.inf
    keep=np.flatnonzero((score==maximum_filter(score,size=9))&np.isfinite(score))
    j,i=map(int,tile.split('_'))
    k=keep[np.argsort(score.flat[keep])[::-1][:n]]
    row,col=np.unravel_index(k,score.shape)
    return np.c_[i*4.5-180+(col+.5)*STEP,90-j*4.5-(row+.5)*STEP,score[row,col],delta[row,col],v[row,col]]
def check():
    data=candidates()
    images(data)
    rows=[];results=[]
    for c in data.values():
        for r in c:rows.append(r)
    df=pd.DataFrame(rows)
    # One event per tile-date. For multiple plausible CMR granules allow the
    # nearest interpolated fix on every real AND permuted date.
    rng=np.random.default_rng(17701)
    nperm=20000
    buf={}
    details=[]
    for tile,g in df.groupby('tile'):
        days=sorted(g.date.unique())
        n=len(days)
        order=rng.random((nperm,n)).argsort(axis=1)
        print(tile,n,flush=True)
        for method in ['contrast','simple']:
            dists={k:np.full((n,n),np.inf)for k in [1,5,12]}
            for j,d in enumerate(days):
                a=(lights if method=='contrast' else peaks)(d,tile,12)
                if not len(a):continue
                ds=sep(g.lon.to_numpy()[:,None],g.lat.to_numpy()[:,None],a[None,:,0],a[None,:,1])
                for i,h in enumerate(days):
                    x=np.flatnonzero(g.date==h)
                    for k in dists:dists[k][i,j]=ds[x,:k].min()
                    if i==j:
                        t,p=np.unravel_index(np.argmin(ds[x,:5]),ds[x,:5].shape)
                        details.append(dict(tile=tile,day=d,method=method,times=len(x),best_rank=int(p+1),
                                   contrast=round(a[p,2],3),peak_lon=round(a[p,0],6),peak_lat=round(a[p,1],6),
                                   time=str(g.iloc[x[t]].time),distance_km=round(ds[x[t],p],4)))
            for k,s in dists.items():
                for rad in [3,5,10]:
                    observed=(s.diagonal()<=rad).sum()
                    shuffled=(s[np.arange(n),order]<=rad).sum(axis=1)
                    key=(method,k,rad)
                    if key not in buf:buf[key]=[0,0,np.zeros(nperm,dtype=int)]
                    buf[key][0]+=n
                    buf[key][1]+=observed
                    buf[key][2]+=shuffled
    for (method,k,rad),(n,obs,test) in buf.items():
        results.append(dict(method=method,top=k,radius=rad,n=n,observed=obs,mean=test.mean(),
                         p95=np.percentile(test,95),rank=(1+(test>=obs).sum())/(1+nperm)))
    export('ship_checks',details)
    export('ship_permutations',results)
    print(pd.DataFrame(results).to_string(index=False))
if __name__=='__main__':check()
