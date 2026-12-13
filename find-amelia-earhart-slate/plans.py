"""Compare equally sized review areas with held-out simulations.

Use disjoint early and late blocks in each family. For the shape test
we compare *one* 400 or 144 sq NM region. The second calculation uses
up to three disjoint squares, without fixing the first square in advance.
"""
from pathlib import Path
import argparse,csv
import numpy as np
from scipy.signal import fftconvolve
from shapely.geometry import Polygon,Point
import shapely as sh
from skyreport import coordinates,sweep
from coverage import run
from orbits import LO,SHAPE,ROT
import patterns
import focus_report
from focus import FROZEN

FIRST=LO+20
TRACKS=['square','northup','disk','along','across','long','wide']


def families(skip_end=False):
    labels=[];groups={};train=[];test=[]
    def add(name,a,b,sets):
        for group in sets:groups.setdefault(group,[]).append(len(labels))
        labels.append(name);train.append(a);test.append(b)
    data=focus_report.load()
    keys,ids,_,v,h,_=data
    ix=[keys.index(k) for k in ids]
    halves=[]
    for sl in (slice(0,2),slice(2,None)):
        u=h[sl].mean(0)/v[sl].mean((0,1,2,3))[ix,-1,None,None]
        halves.append(u.reshape(-1,SHAPE[0],2,SHAPE[1],2).sum((2,4)))
    for i,name in enumerate(ids):
        fix,wind,policy,setting=name.split('_')
        if setting not in ['basic','near']:continue
        sets=['general']
        if setting=='basic':
            sets.append('steering')
            if wind!='carry':
                sets.append('adjusted')
                if policy in ['open','partial75']:sets.append('forecast')
                if policy=='open':sets.append('steady')
            if policy=='open':sets.append('persistence')
        else:sets.append('radio')
        add('focus_'+name,halves[0][i],halves[1][i],sets)
    del data,h,v,halves
    for study in (['ladder'] if skip_end else ['ladder','endtime']):
        raw=patterns.read(study)
        a,b=patterns.maps(raw)[-2:]
        for i,name in enumerate(raw[1]):
            sets=[]
            if study=='ladder':
                fix,mode,route,setting=name.split('_')
                if setting=='heading':continue
                if setting=='basic':
                    sets.extend(['ladders','steering','general'])
                    if mode!='carry':sets.append('observed')
                if setting=='radio':sets.extend(['radio','ladderRadio','general'])
            else:
                mode,route,clock,setting=name.split('_')
                if setting=='basic':continue
                if clock in ['call','soon']:
                    if setting=='radio':sets.extend(['immediate','radio','general'])
                    if setting=='exclude':sets.append('excluded')
                    sets.append('prompt')
                if setting=='radio' and clock in ['half','later','high','linked']:
                    sets.extend(['radio','longer','general'])
            if sets:add(study+'_'+name,a[i],b[i],sets)
        del a,b,raw
    groups['observed']+=groups['adjusted']
    A,B=np.stack(train),np.stack(test)
    for m in [A,B]:
        assert np.all(m>=0) and m.sum((1,2)).max()<1.00001
    assert len(set(labels))==len(labels)
    return labels,groups,A,B


def kernels(side):
    a=side/2
    r=side/np.sqrt(np.pi)
    half=np.sqrt(2.)
    outline=np.array([[-1.,-1],[-1,1],[1,1],[1,-1]])
    def rectangle(s,b):
        return Polygon(outline*[s*a,b*a])
    shapes=[rectangle(1,1),Polygon(a*outline@ROT.T),Point(0,0).buffer(r,quad_segs=256),
            rectangle(half,1/half),rectangle(1/half,half),rectangle(2,.5),rectangle(.5,2)]
    x,y=np.meshgrid(np.arange(-20,20,2),np.arange(-20,20,2),indexing='ij')
    cells=sh.box(x,y,x+2,y+2)
    for kind,shape in zip(TRACKS,shapes):
        q=sh.area(sh.intersection(cells,shape))/4.
        if kind=='disk':q*=side**2/(4*q.sum())
        assert abs(q.sum()*4-side**2)<1.e-7 and q.max()<=1.00001
        np.testing.assert_allclose(q,q[::-1,::-1],atol=1.e-10)
        yield kind,q


def scores(m,kernel):
    # Each 2 NM bin is uniform within its boundaries. The convolution
    # uses a centrally symmetric area kernel at every 2 NM vertex.
    return np.maximum(fftconvolve(m,kernel[None],mode='valid',axes=(1,2)),0.)


def trials(names,groups,A,B,side):
    # Stream the groups in batches to avoid retaining all model maps.
    low={g:[] for g in groups}
    ratios={g:[] for g in groups}
    high={g:[] for g in groups}
    values={}
    for tag,mask in kernels(side):
        a=scores(A,mask)
        if tag=='square':
            d=(40-side)//4
            np.testing.assert_allclose(a,sweep(A,side)[:,d:-d,d:-d],atol=1.e-10)
        values[tag]=a.max((1,2))
    den=np.stack(list(values.values())).max(0)
    assert den.min()>0
    choices={g:[] for g in groups}
    bestTest=[]
    for tag,mask in kernels(side):
        a=scores(A,mask);b=scores(B,mask)
        bestTest.append(b.max((1,2)))
        for group,ix in groups.items():
            m=a[ix];rel=(m/den[ix,None,None]).min(0)
            for obj,z in [('relative',rel),('absolute',m.min(0))]:
                i,j=np.unravel_index(z.argmax(),z.shape)
                pt=FIRST+2*np.array([i,j])
                choices[group].append((obj,tag,z[i,j],pt,m[:,i,j],b[ix,i,j]))
        del a,b
    test=np.stack(bestTest).max(0)
    rows=[]
    for group,ix in groups.items():
        for obj in ('relative','absolute'):
            data=[r for r in choices[group] if r[0]==obj]
            win=max(r[2] for r in data)
            for _,tag,v,pt,base,b in data:
                q=b/test[ix]
                row=[group,len(ix),side,obj,tag,int(v==win),*pt,*coordinates(pt),v,
                     base.min(),*np.percentile(b,[0,50,100]),q.min(),names[ix[int(q.argmin())]]]
                rows.append(row)
                if v==win:
                    print('WIN',group,len(ix),side,obj,tag,pt.tolist(),
                      'retest % low med high eff',np.round(np.r_[np.percentile(b,[0,50,100]),q.min()]*100,3),flush=True)
    return rows


def squares(names,groups,A,B):
    rows=[]
    for group in ['steady','adjusted','observed','steering','radio','immediate','prompt','general']:
        if group not in groups:continue
        ix=groups[group]
        a=sweep(A[ix]);b=sweep(B[ix])
        subset=[names[i] for i in ix];per={group:list(range(len(ix)))}
        for k in [1,2,3]:
            val=run(subset,per,a,group,20,k)
            points=np.array(val['choice'])
            j,l=((points-LO-10)//2).T
            t=b[:,j,l].sum(1)
            from pack_check import cut
            den=np.concatenate([cut(b[i:i+24],10,k) for i in range(0,len(b),24)])
            ratios=t/den
            assert ratios.max()<1.00001
            print('RETEST',group,k,points.tolist(),'mass %, efficiency %',
                  np.round(100*np.r_[np.percentile(t,[0,50,100]),ratios.min()],3),flush=True)
            row=[group,len(ix),k,*points.ravel(),*(['']*(6-k*2)),val['efficiency'],
                  *np.percentile(t,[0,50,100]),ratios.min(),subset[int(ratios.argmin())]]
            rows.append(row)
    return rows


def test():
    import itertools
    h=np.random.default_rng(605).random((2,*SHAPE))
    for width in [12,20]:
        for k,q in kernels(width):
            a=scores(h,q)
            for i,j in itertools.product([0,77,170],[0,44,100]):
                np.testing.assert_allclose(a[:,i,j],(h[:,i:i+20,j:j+20]*q).sum((1,2)),atol=1.e-11)
        print('checked area, shape and convolution',width,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    p.add_argument('--no-end',action='store_true')
    p.add_argument('--test',action='store_true')
    a=p.parse_args();test()
    if not a.test:
        data=families(a.no_end)
        rows=trials(*data,20)+trials(*data,12)
        if a.out:
            with open(a.out+'-shapes.csv','w',newline='') as f:
                w=csv.writer(f)
                w.writerow(['group','cases','side','goal','shape','winner','s','b','lat','lon','score','trainMin',
                           'testMin','median','testMax','worstRel','limiting']);w.writerows(rows)
        rows=squares(*data)
        if a.out:
            with open(a.out+'-squares.csv','w',newline='') as f:
                w=csv.writer(f)
                w.writerow(['group','cases','count','s1','b1','s2','b2','s3','b3','trainRel',
                           'testMin','median','testMax','worstRel','limiting']);w.writerows(rows)
