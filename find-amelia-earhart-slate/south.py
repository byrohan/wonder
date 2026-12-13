"""Is the southern blank at 48 h due to resolution or track selection?"""
import numpy as np
import shapely
from sample import Archive
from sea import ROT
from replay import records
from forty import sample,table40,CASES
from windage import offset

ROWS=np.array([5,14,20,25,33,37])-1
CENTER=np.array([-55.,-20.])
AREA=shapely.box(-70,-30,-40,-10)


def distance(paths,delay,level=-.833,mode='jac',rect=AREA):
    r=records(delay,48,level,mode)
    # Seven vessels, daylight only. Compare continuous relative motion
    # to a rectangle in s,b (no grid of hypothetical origins).
    r=r[r[:,7]<7]
    i=r[:,0].astype(int)
    d=paths[:,i+1]-paths[:,i]
    p=(r[:,3:5]-paths[:,i]-r[:,1,None]*d)@ROT.T
    q=(r[:,5:7]-paths[:,i]-r[:,2,None]*d)@ROT.T
    lines=shapely.linestrings(np.stack([p,q],axis=2))
    return shapely.distance(rect,lines).min(axis=1)


def run():
    sb,w=table40()
    assert len(set(map(tuple,sb[ROWS])))==6
    assert (abs(sb[ROWS]-CENTER)<[15,10]).all()
    z=Archive()
    print('Six cells',ROWS+1,'published sum',w[ROWS].sum())
    for desc,extra in [('long',{}),('short',dict(hours=48)),('wider',dict(hours=48,radius=150))]:
        ix,near=sample(z,sb@ROT,**extra)
        print(desc,len(ix),len(np.unique(z.ids[ix])),'IDs')
        paths=z.paths(ix,48)
        def report(kind,m):
            j=m.argmin()
            print(kind,'min NM %.3f'%m[j],'ID',z.ids[ix[j]],'date',z.t[ix[j]].astype('datetime64[s]'),
                  'windows within 7,10 NM',np.sum(m<=7),np.sum(m<=10))
        ds=[]
        for d,r in CASES:
            p,_=offset(paths,CENTER@ROT,r*.01,delay=d)
            ds.append(distance(p,d))
        report('best of 15',np.min(ds,axis=0))
        report('zero delay no wind',ds[0])
        if desc=='long':
            # Correct for evaluating leeway at each cell instead of group centre.
            subset=sb[ROWS]
            vals=[]
            for s,b in subset:
                g=shapely.box(s-5,b-5,s+5,b+5)
                for d,r in CASES:
                    p,_=offset(paths,np.array([s,b])@ROT,.01*r,delay=d)
                    vals.append(distance(p,d,rect=g))
            report('cellwise best of 15',np.min(vals,axis=0))
            variants=[distance(paths,0,-6.,mode) for mode in ('jac','log28','log20','chart','evening','shore')]
            report('zero delay no wind, best of 6 tracks + civil twilight',np.min(variants,axis=0))
    # Months outside the June–August restriction, no delay or additional wind.
    ix=np.unique(np.concatenate([z.select(c,hours=48,summer=False) for c in sb@ROT]))
    print('annual 48h',len(ix),len(np.unique(z.ids[ix])),'IDs')
    report('all months, no added wind',distance(z.paths(ix,48),0))


if __name__=='__main__':run()
