"""Compare recovered local winds with heading, forecast and changed reversals."""
import argparse
import numpy as np
from steering import RUN,CHOICES,GAIN,LEGS
from sight import FIELDS,LO,SHAPE,WINDOWS
from reports import sweep
from bundle import CACHE,centre,solve
from scipy.ndimage import label

CENTRES=np.array([[88,-12],[14,22],[-48,-20],[74,-27],[14,-53],[2,-14]])
KEYS=['G','E','S','WestNW','W','I']


def read(key,n=12):
    hist=[]
    avg=[]
    for i in range(n):
        with np.load(RUN/f'{key}_{i}.npz') as f:
            names=f['names'].tolist()
            g=f['grid'].astype(float)
            stats=f['stats'].mean((0,2))
            hist.append(g)
            avg.append(stats)
            for j,(s,b) in enumerate(CENTRES[:3]-LO):
                hit=g[:,s-10:s+10,b-10:b+10].sum((1,2))
                np.testing.assert_allclose(hit,stats[:,j+2],atol=1.e-8)
    y=np.mean(hist,0)
    if n==12 and (CACHE/'dawn.npz').exists():
        with np.load(CACHE/'dawn.npz') as f:
            org=f['h'].mean(0)[f['names'].tolist().index(key)]
        np.testing.assert_allclose(y[names.index('g100')],org,atol=1.e-9)
    return names,y,np.stack(avg)


def report(key,seq):
    names,y,stats=seq
    for j,name in enumerate(names):
        p,w,v=sweep(y[j],10)
        h=v[tuple((CENTRES-LO-10).T)]
        win=KEYS[h.argmax()]
        diff=100*(stats[:,j,2]-stats[:,j,4])
        a=stats[:,j,11].mean()
        print(key,name,','.join(map(str,p)),round(w*100,3),'G E S WestNW W I',
              ' '.join(f'{x*100:.3f}' for x in h),'best',win,'G−S mean sd wins',
              round(diff.mean(),3),round(diff.std(ddof=1),3),int(sum(diff>0)),'edge',round(100*a,3))


def compromise(results):
    rows=[]
    for key,(names,y,_) in results.items():
        for name,g in zip(names,y):rows.append((key,name,g))
    def use(name,criterion):
        keep=[(k,tag,x) for k,tag,x in rows if criterion(k,tag)]
        for r in (10,5):
            a=np.stack([sweep(x,r)[2] for k,tag,x in keep])
            # All single-window scores are evaluated directly, at all centres.
            rel=a/a.max((1,2))[:,None,None]
            v=rel.min(0)
            ix=np.unravel_index(v.argmax(),v.shape)
            w=a[:,ix[0],ix[1]]
            adverse=keep[rel[:,ix[0],ix[1]].argmin()][:2]
            close=centre(np.argwhere(v>=.95*v[ix]),r)
            groups=label(v>=.95*v[ix],np.ones((3,3)))[1]
            print('set',name,len(a),'side',2*r,'location',centre(ix,r),'minimum',round(v[ix],4),
                  'min median max',np.round(100*np.percentile(w,[0,50,100]),3),'adverse',adverse,
                  'near',len(close),groups,'range',close.min(0),close.max(0))
    for low in [0,25,40,50,60,65,70,75,80,85,90,95,100]:
        use('minGain'+str(low),lambda k,t: t.startswith('g') and low<=int(t[1:])<=100)
    use('over',lambda k,t:t.startswith('g') and 80<=int(t[1:])<=120)
    use('local',lambda k,t:t.startswith('local'))
    use('foreAndLocal',lambda k,t:t.startswith('local') or t=='g100')
    use('legs',lambda k,t:t in LEGS)
    use('realigned',lambda k,t:not t.startswith('g') or 80<=int(t[1:])<=120)
    use('all',lambda k,t:True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    a=p.parse_args()
    results={}
    for k in CHOICES:
        results[k]=read(k,a.count)
        report(k,results[k])
    compromise(results)
