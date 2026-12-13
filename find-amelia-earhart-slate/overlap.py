"""Estimate and independently test changes of registration between mosaics.

Predict local displacements solely from texture at least 560 m away in
the common UTM frame. Compare with a check window not used in that fit.
"""
import argparse
import itertools
import time
import numpy as np
from scipy.spatial import cKDTree
from register import experiment,DIR,translate,prep
from snippets import cut
from waitt import inventory,ordered


def estimate(t,centres,min_sep=560,max_sep=1450,limit=9,quality=.15,margin=.05):
    good=(t[:,8]>=quality)&(t[:,8]-t[:,10]>margin)
    pool=t[good]
    tree=cKDTree(pool[:,2:4])
    z=[]
    for i,p in enumerate(centres):
        ix=tree.query_ball_point(p,max_sep)
        u=pool[ix]
        d=np.linalg.norm(u[:,2:4]-p,axis=1)
        k=np.argsort(d)
        k=k[d[k]>=min_sep][:limit]
        if len(k)<3:continue
        a=u[k,6:8]
        med=np.median(a,axis=0)
        dev=np.median(np.linalg.norm(a-med,axis=1))
        z.append([i,*med,dev,len(k),d[k[0]],d[k[-1]]])
    return np.array(z).reshape(-1,7)


def test_at(a,b,pa,pb,delta,h=115,s=64):
    # h+44 in A and h+44+64 in B. To keep this check separate from
    # training patches (radius 180+44+64) use Chebyshev distance in fit.
    r=h+44
    xa,va=prep(cut(a,*pa,r),'dark')
    xb,vb=prep(cut(b,*pb,r+s),'dark')
    xa=xa[44:-44,44:-44]
    va=va[44:-44,44:-44]
    tr,tc=np.rint(delta).astype(int)
    def at(u,m,n):
        return u[44+s+m:44+s+m+2*h,44+s+n:44+s+n+2*h]
    shifts=[(0,0),(tr,tc),(-tr,-tc),(-tc,tr),(tc,-tr)]
    common=va.copy()
    for v in shifts:common*=at(vb,*v)
    x=xa*common
    def cosine(q):
        y=q*common
        return np.sum(x*y)/np.sqrt(max(1.e-8,np.sum(x*x)*np.sum(y*y)))
    return [common.mean()]+[cosine(at(xb,*v)) for v in shifts]


def process(i,j,spacing=180):
    path=DIR/f'validate_{i}_{j}_{spacing}.npz'
    if path.exists():return
    start=time.monotonic()
    tab=inventory()
    # The larger mosaic by compressed size is the reference by convention.
    q,r=tab[i],tab[j]
    a=q.read(); b=r.read()
    t=experiment(i,j,a,b,q,r,spacing,180,64,'dark',40)
    # 740 m Euclidean separation implies at least 523 m on one axis.
    # 523 > (180+44+64)+(115+44+64)=511, even for opposing offsets.
    z=estimate(t,t[:,2:4],min_sep=740)
    out=[]
    for k,dr,dc,dev,n,lo,hi in z:
        u=t[int(k)]
        s=test_at(a,b,u[2:4].astype(int),u[4:6].astype(int),(dr,dc))
        out.append([*u[2:6],dr,dc,dev,n,lo,hi,*s])
    v=np.asarray(out).reshape(-1,16)
    tmp=path.with_suffix('.part.npz')
    np.savez(tmp,train=t,test=v)
    tmp.replace(path)
    print('pair',i,j,'patches',len(t),'evaluated',len(v),'sec',round(time.monotonic()-start,1),flush=True)


def eligible(num):
    tab=inventory()
    for a,b in itertools.combinations(ordered()[:num],2):
        q,r=sorted([tab[a],tab[b]],key=lambda x:(-x.size,x.uid))
        x,y=q.box,r.box
        dim=[min(x[k+1],y[k+1])-max(x[k],y[k]) for k in (0,2)]
        if min(dim)>360:yield q,r


def run(num,watch,spacing):
    DIR.mkdir(exist_ok=True,parents=True)
    end=time.monotonic()+60*watch
    pairs=list(eligible(num))
    while True:
        todo=[(q,r) for q,r in pairs if not (DIR/f'validate_{q.uid}_{r.uid}_{spacing}.npz').exists()]
        if not todo:break
        ready=[(q.uid,r.uid) for q,r in todo if q.path.exists() and r.path.exists()]
        for i,j in ready:process(i,j,spacing)
        if not ready:
            if time.monotonic()>=end:
                print('waiting for',len(todo),'pairs')
                break
            time.sleep(60)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=7)
    p.add_argument('--watch',type=int,default=0)
    p.add_argument('--spacing',type=int,default=180)
    a=p.parse_args()
    run(a.count,a.watch,a.spacing)
