"""Check cross-mosaic displacements and the abundance of bright-dark pairs."""
import argparse
import numpy as np
from overlap import DIR,eligible
from snippets import scores
from contacts import CACHE
from waitt import inventory,ordered


def compare(count,spacing=180):
    print('TiFFs',count,'spacing',spacing,'m')
    for q,r in eligible(count):
        path=DIR/f'validate_{q.uid}_{r.uid}_{spacing}.npz'
        with np.load(path) as f:
            t,v=f['train'],f['test']
        z=t[(t[:,8]>=.15)&(t[:,8]-t[:,10]>.05)]
        d=np.linalg.norm(z[:,6:8],axis=1)
        print('pair',q.uid,r.uid,'eligible patches',len(t),'distinct peaks',len(z))
        if len(z):
            print('drow dcol',np.median(z[:,6:8],0),'norm p10/50/90',np.percentile(d,[10,50,90]).round(2),
                  'above 18',sum(d>18),'on search boundary',sum((np.abs(z[:,6:8])==64).any(1)))
        for limit in [np.inf,5]:
            good=(v[:,10]>=.6)&(v[:,6]<limit)
            x=v[good]
            if not len(x):continue
            med=np.median(np.linalg.norm(x[:,4:6],axis=1))
            print('check',len(x),'mad below',limit,'cosine 0/fit/inverted/rotations',
                  x[:,11:].mean(0).round(4),'wins v nominal',sum(x[:,12]>x[:,11]),
                  'v all',sum(x[:,12]==x[:,11:].max(1)),'median predicted displacement',round(med,2))
            # Large checkerboard spacing, retaining only one phase of the lattice.
            for yy in (0,1):
                for xx in (0,1):
                    h=x[(x[:,2]//spacing%2==yy)&(x[:,3]//spacing%2==xx)]
                    if len(h):print('phase',yy,xx,len(h),'mean gain',round(float(np.mean(h[:,12]-h[:,11])),4))


def abundance(count):
    sums=[]
    for q in ordered()[:count]:
        with np.load(CACHE/f'{q}.npz') as f:
            sums.append(f['items'][:,2:4].sum(axis=0,dtype='d'))
    print('nonwhite vs eligible',np.sum(sums,axis=0,dtype='d'))
    p=scores(count,'contrast')
    print('96 m cells with usable pixels',len(p),'contrast levels')
    for threshold in [10,20,30,40,50,60]:
        print(threshold,(p[:,3]>=threshold).sum())
    print('top five, uid row column score mean reference RMS',p[:5].round(2).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=7)
    p.add_argument('--spacing',type=int,default=180)
    a=p.parse_args()
    compare(a.count,a.spacing)
    abundance(a.count)
