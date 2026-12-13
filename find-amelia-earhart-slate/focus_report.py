"""Confirmatory tests of prechosen squares, area fractions and daylight reach."""
import argparse,csv
import numpy as np
from focus import ROOT,COLS,FROZEN,TEST,OVER,LO,SHAPE,FIX,WIND,FORECASTS
from reports import sweep
from seareach import DIR,TAGS,VARIANTS,RATES
from skyreport import coordinates


def load(first=112,blocks=4,count=4,n=20000):
    table=[];maps=[];hist=[];rows=0
    for i in range(first,first+blocks*count,count):
        with np.load(ROOT/f'n{n}/{i}-{count}.npz') as f:
            if not table:keys=f['keys'].tolist();ids=f['ids'].tolist();names=f['release'].tolist()
            assert f['keys'].tolist()==keys and f['ids'].tolist()==ids and f['release'].tolist()==names
            assert f['cols'].tolist()==COLS
            table.append(f['values'].reshape(count,len(FORECASTS),2,len(keys),len(COLS)))
            maps.append(f['h'].astype(float));hist.append(f['hist'].astype(float))
            rows+=int(f['total'])
    print('focus approaches',rows,flush=True)
    return keys,ids,names,np.stack(table),np.stack(maps),np.stack(hist).mean(0)


def normalize(z):
    assert z[...,-1].min()>0
    return z[...,:-2]/z[...,[-1]]


def pooled(data):
    keys,ids,rel,v,h,r=data
    z=v.sum((0,1,2,3))
    a=z[:,-1]/np.prod(v.shape[:4])
    x=normalize(z)
    ess=z[:,-1]**2/z[:,-2]
    full=h.mean(0)/a[[keys.index(k) for k in ids],None,None]
    release=r/a[[keys.index(k) for k in rel],None,None,None]
    return a,x,ess,full,release


def study(data,path):
    keys,ids,rel,v,h,r=data
    a,x,ess,full,release=pooled(data)
    ix=[keys.index(k) for k in ids]
    byseed=normalize(v.sum((2,3)))
    byforecast=normalize(v.sum((0,1,3)))
    np.testing.assert_allclose(full.sum((1,2)),x[ix,COLS.index('grid')],atol=1.e-7)
    for key,pt in {**FROZEN,'common':FROZEN['mid'],'inner':FROZEN['mid']}.items():
        d=6 if key=='common' else 5 if key=='inner' else 10
        i,j=pt-LO
        np.testing.assert_allclose(full[:,i-d:i+d,j-d:j+d].sum((1,2)),x[ix,COLS.index(key)],atol=1.e-7)
    print('smallest ESS',ess.min(),'largest clip',x[:,COLS.index('clip')].max())
    groups={name:[] for name in ['local','surface','old','standard','mixed','radio','wide','plain','pilot','all']}
    for j,key in enumerate(ids):
        fix,mode,rule,test=key.split('_')
        if test=='basic':
            groups['pilot'].append(j)
            if rule=='open':
                groups['standard'].append(j)
                if mode=='local':groups['local'].append(j)
                if mode=='carry':groups['old'].append(j)
                else:groups['surface'].append(j)
            if mode!='carry' and rule in ['partial75','open']:groups['mixed'].append(j)
        if mode!='carry' and rule=='open':
            if test in ['basic','mi','near']:groups['radio'].append(j)
            if test in ['basic','wide']:groups['wide'].append(j)
            if test in ['basic','noSurvey']:groups['plain'].append(j)
        groups['all'].append(j)
    head=['case','meanWeight','ESS','beatsB','beatsG','minCore','maxCore',*COLS[:-2]]
    rows=[]
    for j,key in enumerate(keys):
        seeds=byseed[:,:,j]
        core=seeds[:,:,COLS.index('common')]
        wins=[np.sum(seeds[:,:,COLS.index('mid')]>seeds[:,:,COLS.index(k)]) for k in ('B26','G2')]
        rows.append([key,a[j],ess[j],*wins,core.min(),core.max(),*x[j]])
    if path:
        with open(path+'.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(head);z.writerows(rows)
        with open(path+'-forecasts.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(['forecast','case',*COLS[:-2]])
            for j,model in enumerate(FORECASTS):
                for k,name in enumerate(keys):
                    if name in ids:z.writerow([model,name,*byforecast[j,k]])
    rows=[]
    for size in [20,12,10]:
        r=size//2
        best=[];centres=[];relatives=[];first=[];second=[]
        for j,image in enumerate(full):
            pt,value,area=sweep(image,r)
            relscore=area/value
            centers=FROZEN['mid']-LO-r
            score=relscore[tuple(centers)]
            low=[];test=[];dist=[]
            for block in h:
                c,den,s=sweep(block[j],r)
                low.append(s[tuple(centers)]/den)
                test.append(s[tuple(pt-LO-r)]/den);dist.append(np.linalg.norm(c-pt))
            for store,part in [(first,h[:2]),(second,h[2:])]:
                if len(part):
                    _,den,s=sweep(part[:,j].mean(0),r)
                    store.append(s/den)
            best.append(value);centres.append(pt);relatives.append(relscore)
            rows.append([ids[j],size,*pt,value,score,min(low),min(test),max(dist)])
        for group,use in groups.items():
            minimum=np.stack([relatives[j] for j in use]).min(0)
            ind=np.array(np.unravel_index(minimum.argmax(),minimum.shape))
            center=ind+LO+r
            key=['inner','common','mid'][[10,12,20].index(size)]
            z=x[np.array(ix)[use],COLS.index(key)]
            eff=z/np.array(best)[use]
            held=0.
            if second:
                one=np.stack([first[j] for j in use]).min(0)
                two=np.stack([second[j] for j in use]).min(0)
                held=two.ravel()[one.argmax()]
            print('window',size,group,len(use),'locked mass min/median/max, worst eff %',
                 np.round(np.r_[np.percentile(z,[0,50,100]),eff.min()]*100,3),
                 'new',center,'eff, retest first %',np.round(np.r_[minimum.max(),held]*100,3),flush=True)
    if path:
        with open(path+'-windows.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(['case','side','s','b','best','lockedRel','lockedBlockMin','bestBlockMin','blockSpread'])
            z.writerows(rows)
    reach(rel,release,x[[keys.index(k) for k in rel]],path)


def reach(names,h,x,path):
    rows=[]
    hits=np.zeros((len(names),len(OVER),len(RATES),len(VARIANTS)))
    mass=h.sum((2,3))
    np.testing.assert_allclose(mass,x[:,[COLS.index(k) for k in OVER]],atol=1.e-7)
    for j,site in enumerate(OVER):
        for t,rate in enumerate(RATES):
            with np.load(DIR/f'{site}_{t}.npz') as f:
                assert f['edges'].max()<.001
                reach=f['grid'][:,TAGS.index('48h')].astype(float)
                hits[:,j,t]=np.einsum('quv,luv->ql',h[:,j],reach)
                assert np.all(hits[:,j,t]<=mass[:,[j]]+1.e-8)
    for i,name in enumerate(names):
        for j,site in enumerate(OVER):
            for q,rate in enumerate(RATES):
                for k,method in enumerate(VARIANTS):
                    w=mass[i,j];r=hits[i,j,q,k]
                    rows.append([name,site,rate,method,w,r/w if w else '',w-r*.25,w-r*.5,w-r])
    for mode in WIND:
        for rule in ['open','fixwind','fresh']:
            for setting in ['basic','near']:
                ix=[k for k,name in enumerate(names) if name.endswith(f'_{mode}_{rule}_{setting}')]
                j=OVER.index('mid')
                z=mass[ix,:,None,None];v=hits[ix]
                f=np.percentile(v[:,j]/z[:,j],[0,100])
                print('ocean',mode,rule,setting,'fraction seen if visible',
                      (100*f).round(2),'mid leads B/G of',len(ix)*12,
                      [int(np.sum((z-q*v)[:,j]>(z-q*v)[:,4:].max(1))) for q in [0.,.25,.5,1.]])
    if path:
        with open(path+'-reach.csv','w',newline='') as f:
            z=csv.writer(f);z.writerow(['case','site','windage','matcher','mass','reach','left25','left50','left100'])
            z.writerows(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    p.add_argument('--blocks',type=int,default=4)
    z=p.parse_args()
    study(load(blocks=z.blocks),z.out)
