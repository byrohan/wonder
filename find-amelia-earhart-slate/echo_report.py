"""Apply fixed geometric cuts to two-mosaic comparisons.

These are descriptive scores on a selected sample of interesting patches,
not a test of object identity. Opposite.py checks raw-data opportunities.
"""
import argparse
import numpy as np
from scipy.spatial import cKDTree
from contacts import CACHE
from waitt import inventory,ordered
from echoes import path,eligible,fields,labels,DISKS
from opposite import survey


def read(count,minimum=10):
    g=[];y=[]
    for q,r in eligible(count):
        with np.load(path(q,r,minimum)) as f:
            g.append(f['reg']);y.append(f['discs'].astype(float))
    return np.vstack(g),np.vstack(y)


def positions(a):
    t=inventory()
    return np.array([t[int(q)].locate(i,j) for q,i,j,*_ in a])


def independent(a,index,gap=100):
    if not len(index):return np.asarray(index,int)
    z=positions(a[index])
    tree=cKDTree(z)
    ok=np.ones(len(z),bool)
    for i in range(len(z)):
        if ok[i]:
            ok[tree.query_ball_point(z[i],gap)]=False
            ok[i]=True
    return np.asarray(index)[ok]


def source(a,count,fraction=.5):
    store={}
    for i in ordered()[:count]:
        p=CACHE/f'blobs_{i}_10_{fraction:g}.npy'
        for x in np.load(p):
            store[tuple(x[:3])]=x[4:]
    return np.stack([store[tuple(x[:3])] for x in a])


def geometry(z):
    # hd coherence area axis short long edge
    hd,conf,area,angle,minor,major,edge=z.T
    diff=abs((angle-hd+90)%180-90)
    elongated=(conf>.6)&(area>=8)&(edge==0)&(major>1.6*minor)&(major>=10)&(major<=25)
    return elongated,diff


def rules(a,y):
    d=np.linalg.norm(y[:,0,3:5]-a[:,5:7]-a[:,7:9],axis=1)
    ratio=np.minimum(a[:,3],y[:,0,5])
    valid=(a[:,9]>=.15)&(a[:,9]-a[:,10]>.05)&(abs(a[:,7:9]).max(1)<64)
    target=(y[:,0,2]==441)
    full=a[:,-1]==25
    return valid,target,full,d,ratio


def overview(count):
    a,y=read(count)
    bl=source(a,count)
    size,delta=geometry(bl)
    valid,target,full,d,ratio=rules(a,y)
    print('all matches, full central, all discs, qualified full',len(a),target.sum(),full.sum(),(valid&full).sum())
    score=y[:,:,5]
    for mask,label in [(full,'complete'),(valid&full,'registered'),(valid&full&size,'lane size'),
                       (valid&full&size&(delta>=20),'crossing size')]:
        ix=independent(a,np.argsort(-a[:,3])[mask[np.argsort(-a[:,3])]])
        p=score[ix]
        if not len(ix):continue
        for t in [10,15,20]:
            v=p[a[ix,3]>=t]
            if not len(v):continue
            print(label,t,'points',len(v),'strongest at target',sum(v[:,0]>v[:,1:].max(1)),
                  'target>=10/20',[(v[:,0]>=u).sum().item() for u in [10,20]],
                  'controls>=10/20',[(v[:,1:]>=u).sum().item() for u in [10,20]],
                  'target/control medians',np.round([np.median(v[:,0]),np.median(v[:,1:])],2))
    print('ranks by weaker of two scores after alignment')
    for label,extra in [('both',valid&target),('all discs',valid&full),('crossing',valid&target&size&(delta>=20))]:
        order=np.argsort(-ratio)
        ids=independent(a,order[extra[order]])
        print(label,len(ids),'at >=10,15,20,25',[(ratio[ids]>=t).sum().item() for t in [10,15,20,25]])
        for i in ids[:10]:
            print('  A/B',a[i,:3].astype(int).tolist(),int(a[i,4]),y[i,0,3:5].astype(int).tolist(),
                  'pair peak distance degrees lengths',np.round([a[i,3],y[i,0,5],a[i,9],d[i],
                  delta[i],bl[i,5],y[i,0,12]],2).tolist(),'valid',int(a[i,-1]))
    for uid,r,c in [(318979,1525,9964),(318985,1486,5458)]:
        ix=np.flatnonzero((a[:,:3]==[uid,r,c]).all(1))
        print('old contact',uid,r,c,len(ix))
        for i in ix:
            print(a[i].round(3).tolist(),y[i,0].round(2).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=100)
    overview(p.parse_args().count)
