"""Where would a second 400 square NM region add the most?

The first strip stays fixed. Consider disjoint rectangles on the same
integer grid as SCALE. Test the resulting plans on new groups of scenarios.
"""
import csv,argparse
import numpy as np
from nested import smallmaps,LO,SHAPE,coordinates,load
SIZES=np.array([[20,20],[40,10],[10,40]])
FIRST=np.array([13,24])
OFFSET=LO+20

def masks():
    x,y=np.indices(tuple(np.array(SHAPE)-39))+OFFSET[:,None,None]
    return np.stack([(abs(x-FIRST[0])>=20+h//2)|(abs(y-FIRST[1])>=5+w//2)
                     for h,w in SIZES])

def masses(m):
    c=np.pad(m,((1,0),(1,0))).cumsum(0).cumsum(1)
    for h,w in SIZES:
        a=c[h:,w:]+c[:-h,:-w]-c[h:,:-w]-c[:-h,w:]
        i,j=20-h//2,20-w//2
        yield a[i:i+SHAPE[0]-39,j:j+SHAPE[1]-39]

def item(m,id):
    q,x,y=id
    i,j=[x,y]-LO
    r,t=SIZES[q]//2
    return m[i-r:i+r,j-t:j+t].sum()

def train(cases):
    ok=masks()
    scores=[np.ones_like(ok,float) for _ in range(3)]
    total=[]
    for m in cases:
        z=np.where(ok,np.stack(list(masses(m))),0.)
        best=z.max()
        baseline=item(m,(1,*FIRST))
        total.append([baseline,best])
        for win,s in zip(scores,[z/best,(baseline+z)/(baseline+best),z]):
            np.minimum(win,np.where(ok,s,0.),out=win)
    selected={}
    for name,z in zip(['gain','combined','absolute'],scores):
        q,i,j=np.unravel_index(z.argmax(),z.shape)
        x,y=OFFSET+[i,j]
        selected[name]=(q,x,y)
    return selected,np.array(total).T


def report():
    maps=smallmaps()
    joint=list(maps.values())
    d=load();ids=d[1]
    from focus_report import pooled
    basic={k:v for k,v in zip(ids,pooled(d)[3]) if k.endswith('_basic')}
    del d
    groups={'paired':joint,
            'regional':[m for k,m in maps.items() if k[2]!='Olive'],
            'Olive':[m for k,m in maps.items() if k[2]=='Olive'],
            'steering':[m for k,m in basic.items() if '_carry_' not in k],
            'withCarry':list(basic.values())}
    assert list(map(len,groups.values()))==[150,135,15,45,66]
    fixed={'continueNorth':(1,53,24),'continueSouth':(1,-27,24),'NW83':(0,83,-13),'G2':(0,88,-16),'B26':(0,-48,-26)}
    results={};points=fixed.copy();rows=[]
    for g,models in groups.items():
        selected,u=train(models)
        results[g]=u
        for key,q in selected.items():points[g+'_'+key]=q
    for g,models in groups.items():
        a,b=results[g]
        for name,p in points.items():
            shape,x,y=p
            assert masks()[(shape,*(np.array([x,y])-OFFSET))]
            add=np.array([item(m,p) for m in models])
            assert np.all(add<=b+1.e-10)
            if name.startswith('continue'):
                start=FIRST-LO-[20,5]
                i,j=start
                if name.endswith('South'):i-=40
                np.testing.assert_allclose(a+add,[m[i:i+80,j:j+10].sum() for m in models],atol=1.e-11)
            z=[add.min(),add.max(),(a+add).min(),(a+add).max(),
               (add/b).min(),((a+add)/(a+b)).min()]
            rows.append([g,len(a),name,*SIZES[shape],x,y,*coordinates(np.array([x,y])),*z])
            if name in ['NW83','paired_combined','steering_combined',g+'_combined',g+'_gain',g+'_absolute']:
                print(g,name,shape,x,y,np.round(np.array(z)*100,3))
    return rows

def test():
    rng=np.random.default_rng(1001)
    ok=masks();m=rng.random(SHAPE)
    for q,z in enumerate(masses(m)):
        assert z.shape==ok[q].shape
        for _ in range(200):
            i,j=rng.integers(z.shape)
            x,y=OFFSET+[i,j]
            np.testing.assert_allclose(item(m,(q,x,y)),z[i,j],atol=1.e-9)
            lo,hi=np.array([x,y])-SIZES[q]//2,np.array([x,y])+SIZES[q]//2
            overlap=np.minimum(hi,FIRST+[20,5])-np.maximum(lo,FIRST-[20,5])
            assert ok[q,i,j]==(overlap.min()<=0)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True)
    a=p.parse_args();test();rows=report()
    with open(a.out+'.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('family cases label length width s b lat lon addedLow addedHigh totalLow totalHigh gainRatio totalRatio'.split())
        w.writerows(rows)
