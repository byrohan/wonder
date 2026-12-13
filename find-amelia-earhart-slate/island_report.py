"""Wind transfer, search assumptions and Itasca's conjecture. See ISLAND.md."""
import argparse,csv
import numpy as np
from island_run import ROOT,COLS,SITES,FIX,FORECASTS,CORE,ALL,LO
from skyreport import sweep,peak
from coverage import run
from local_check import ROWS

def read(first=36,blocks=4,count=6,n=20000):
    tables=[];maps=[];days=[];rows=0
    for seed in range(first,first+count*blocks,count):
        with np.load(ROOT/str(n)/f'{seed}-{count}.npz') as f:
            if not tables:keys=f['keys'].tolist();ids=f['ids'].tolist()
            assert keys==f['keys'].tolist() and ids==f['ids'].tolist() and f['cols'].tolist()==COLS
            tables.append(f['v'].reshape(count,5,2,len(keys),len(COLS)))
            maps.append(f['h'].astype(float));days.append(f['days']);rows+=int(f['total'])
    print('approaches',rows)
    return keys,ids,np.stack(tables),np.stack(maps),np.stack(days)


def normalize(v):
    mass=v[...,-1]
    assert mass.min()>0.
    return v[...,:-2]/mass[...,None]


def describe(keys,ids,v,g,d,output=None,plan=True):
    n=v.shape[0]*v.shape[1]
    u=v.sum((0,1,2,3))
    x=normalize(u)
    eff=u[:,-1]**2/u[:,-2]
    avg=u[:,-1]/(n*10)
    keep=[keys.index(k) for k in ids]
    h=g.mean(0)/avg[keep,None,None]
    scores=sweep(h)
    centers=[]
    opt=[]
    for ix,p in enumerate(SITES.values()):
        a,b=(p-LO-10)//2
        np.testing.assert_allclose(scores[:,a,b],x[keep,ix],atol=1.e-8)
    for s in scores:
        pt,value=peak(s)
        centers.append(pt);opt.append(value)
    split=normalize(v.sum((2,3)))
    byfore=normalize(v.sum((0,1,3)))
    rows=[]
    rename={'actualSearch':'wedge40'}
    fields=['case','sBest','bBest','peak','grid','minRel','maxDist',
        *[rename.get(k,k) for k in COLS[:-2]],'ESS','left','EbeatsB','EbeatsN']
    track={k:j for j,k in enumerate(ids)}
    seedw=v.sum((1,2,3))[:,:,-1]/(v.shape[1]*10)
    sg=np.stack([sweep(z) for z in g])
    for i,key in enumerate(keys):
        place=['']*6
        if key in track:
            j=track[key];pt=centers[j]
            ix,iy=(np.array(pt)-LO-10)//2
            a=sg[:,j]
            q=a.reshape(len(g),-1).argmax(1)
            c=LO+10+2*np.array(np.unravel_index(q,scores[0].shape)).T
            rel=a[:,ix,iy]/a.max((1,2))
            place=[*pt,opt[j],h[j].sum(),rel.min(),np.linalg.norm(c-pt,axis=1).max()]
        w=split[:,:,i]
        rows.append([key,*place,*x[i],eff[i],avg[i],(w[:,:,0]>w[:,:,1]).sum(),(w[:,:,0]>w[:,:,2]).sum()])
    assert len(rows[0])==len(fields)
    if output:
        with open(output+'.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(fields);z.writerows(rows)
        with open(output+'-forecasts.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(['forecast','case',*SITES,'r30','b30','bLast','b'])
            for j,k in enumerate(FORECASTS):
                for i,name in enumerate(keys):
                    if not name.endswith(('_basic','_close','_soft')):continue
                    item=byfore[j,i];z.writerow([k,name,*item[:len(SITES)],*[item[COLS.index(u)] for u in ['r30','b30','bLast','b']]])
    print('ESS min and clip max',eff.min(),x[:,COLS.index('clip')].max())
    for i,s in enumerate(ids):
        if not s.startswith('base_'):continue
        fix,mode,rule,delay,gain,test=s.split('_')
        if (mode!='local' and not (rule=='gamma' and delay=='straight' and gain=='100' and test=='basic')):continue
        if test!='basic' and not (rule=='gamma' and delay=='straight' and gain=='100'):continue
        j=keep[i]
        stats=[x[j,COLS.index(k)] for k in ['windS','windB','b30','bLast','b']]
        print(s,centers[i],'best E B N G %',np.round(100*np.r_[opt[i],x[j,:4]],3),'wind s b & offsets',np.round(stats,1))
    for mode in CORE:
        for test in ['basic','close','pass','both','nearBoth']:
            ix=[keys.index(f'{k}_{mode}_gamma_straight_100_'+test) for k in FIX]
            print('sector',mode,test,'retained NW-pass sector smaller-wedge %',
               np.round(100*np.c_[avg[ix],x[ix][:,[COLS.index(n) for n in ['passNW','sector','actualSearch']]]].mean(0),3),
               'E B N %',np.round(100*x[ix,:3].mean(0),3))
    for j,fix in enumerate(FIX):
        k=keys.index(f'{fix}_local_gamma_straight_100_basic')
        sums=d[:,:,j].sum((0,1))
        np.testing.assert_allclose(sums[0].sum(),n*10)
        np.testing.assert_allclose(sums[1:].sum(1)/(n*10),x[k,:len(SITES)],atol=1.e-10)
        daily=sums[1:]/sums[0]
        omit=sums.sum(1,keepdims=True)-sums
        print('by date',fix,[row[0] for row in ROWS])
        print('E B N % by shear',np.round(daily[:3]*100,3).tolist())
        print('omit one E minus B, E minus N pp',np.round(np.percentile(
               (omit[1]-omit[2:4])/omit[0]*100,[0,100],axis=1),3).tolist())
    if not plan:return
    groups={p:[] for p in ['local','localRanges','forecasts','corrected','partial','basic','maneuvers','all']}
    for i,name in enumerate(ids):
        f,m,r,h,p,t=name.split('_')
        if r=='gamma' and h=='straight':
            if p=='100':
                if m=='local' and t=='basic':groups['local'].append(i)
                if m=='local' and t in ['basic','close','soft','end30']:groups['localRanges'].append(i)
                if t=='basic':groups['forecasts'].append(i)
                if t in ['basic','close','soft','end30']:groups['corrected'].append(i)
            if t=='basic' and int(p)>=75:groups['partial'].append(i)
            if t=='basic':groups['basic'].append(i)
        if p=='100' and t=='basic':groups['maneuvers'].append(i)
        if t in ['basic','soft','end30']:groups['all'].append(i)
    for name in groups:
        for k in [1,2,3]:run(ids,groups,scores,name,20,k)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--blocks',type=int,default=4)
    p.add_argument('--out')
    p.add_argument('--skip-plan',action='store_true')
    z=p.parse_args()
    describe(*read(blocks=z.blocks),z.out,not z.skip_plan)
