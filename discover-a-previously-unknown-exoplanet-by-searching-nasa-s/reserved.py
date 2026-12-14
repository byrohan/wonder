"""Post-hoc audit of every reserved-data prediction in the original two-sided search.

At each frozen period use only held-out blocks, no timing adjustment.
The signed-rank tail is exact only under independent, symmetric event noise.
"""
from ranking import *
from scipy.stats import binom
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

def measure(lc,r):
    t,y,err,t_sum=lc
    p,e,d=[r[x] for x in ('period','epoch','duration')]
    centers=e+p*np.arange(np.ceil((t[0]-e)/p),np.floor((t[-1]-e)/p)+1)
    # Require each entire window to be inside one reserved block.
    b1,v=blocks(centers-2*d);b2,_=blocks(centers+2*d)
    centers=centers[v&(b1==b2)]
    a,b,c,dd,f,g=np.searchsorted(t,centers[None,:]+np.array([-2.,-.72,-.5,.5,.72,2.])[:,None]*d)
    use=(b-a>=max(1,.4*d/CAD))&(dd-c>=max(1,.55*d/CAD))&(g-f>=max(1,.4*d/CAD))
    if not use.any():return []
    def means(cs):
        return [(cs[j[use]]-cs[i[use]])/(j[use]-i[use]) for i,j in [(a,b),(c,dd),(f,g)]]
    tl,tm,tr=means(t_sum)
    l,m,right=means(y)
    alpha=(tm-tl)/(tr-tl)
    contrast=r['sign']*((1-alpha)*l+alpha*right-m)
    scale=err[c[use]]*np.sqrt(1./(dd-c)[use]+(1.-alpha)**2/(b-a)[use]+alpha**2/(g-f)[use])
    z=contrast/scale
    return z[(z!=0)&np.isfinite(z)]

def audit(k):
    raw=json.loads((D/'blind'/f'{k}.json').read_text())
    if not raw:return []
    t,_,s,val=clean(k)
    with np.load(D/f'{k}.npz') as f:y=f['LC_INIT']*1e6
    ok=(s>0)&val
    t=t[ok];s=s[ok];y=y[ok]
    lc=(t,np.r_[0.,np.cumsum(y,dtype=float)],s,np.r_[0.,np.cumsum(t)])
    out=[]
    for idx,r in enumerate(raw):
        z=measure(lc,r)
        if not len(z):continue
        order=np.argsort(abs(z))
        score=int((np.flatnonzero(z[order]<0)+1).sum())
        n=len(z)
        out.append(dict(kic=k,index=idx,rank=idx%12+1,sign=r['sign'],period=r['period'],epoch=r['epoch'],width_h=r['duration']*24,
                grid=r['grid'],n=n,positive=int((z>0).sum()),neg_rank=score,
                sign_tail=float(binom.sf((z>0).sum()-1,n,.5))))
    return out

def exact(rows):
    # Distribution of sum of independently selected ranks 1..n. P(total negative rank <= observed).
    sizes=defaultdict(list)
    for r in rows:sizes[r['n']].append(r)
    pdf=np.array([1.])
    for n in range(1,max(sizes)+1):
        nxt=np.zeros(len(pdf)+n)
        nxt[:-n]=pdf*.5
        nxt[n:]+=pdf*.5
        pdf=nxt
        if n in sizes:
            cdf=pdf.cumsum()
            for r in sizes[n]:r['signed_rank_tail']=min(1.,float(cdf[r['neg_rank']]))
    for r in rows:r['bonferroni']=min(1.,len(rows)*r['signed_rank_tail'])

def report(rows):
    print('scored',len(rows),'peaks across',len(set(r['kic'] for r in rows)),'targets')
    for s in [1,-1]:
        rr=sorted([x for x in rows if x['sign']==s],key=lambda x:x['signed_rank_tail'])
        print(s,'tails <1e-3/1e-4/1e-5',[sum(x['signed_rank_tail']<t for x in rr) for t in (.001,.0001,.00001)])
        for rank,r in enumerate(rr,1):
            if rank<=8 or s==1 and (r['kic'],r['index']) in {(9718066,1),(8280511,4),(10130039,0),(6021193,0)}:
                print(rank,r['kic'],r['index'],round(r['period'],6),r['positive'],r['n'],'%.3g'%r['signed_rank_tail'],'%.3g'%r['bonferroni'])
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        data=[x for rows in pool.map(audit,selection()) for x in rows]
    exact(data)
    with (D/'reserved.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=data[0].keys())
        w.writeheader();w.writerows(data)
    report(data)
