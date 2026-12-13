"""Aggregate radio and endurance stress tests, retaining block variation."""
import argparse,csv
import numpy as np
from radius import DEST,FIELDS,BOX,FIX,FORECASTS,LO
from skyreport import sweep,peak
from coverage import run


def load(first=24,blocks=3,count=4,n=20000):
    d=[];maps=[];fore=[];total=0
    for seed in range(first,first+count*blocks,count):
        with np.load(DEST/f'n{n}-0' / f'{seed}-{count}.npz') as f:
            if not d:keys=f['keys'].tolist();ix=f['subset'].tolist()
            assert f['keys'].tolist()==keys and f['subset'].tolist()==ix and f['cols'].tolist()==FIELDS
            d.append(f['v']);maps.append(f['h'].astype(float));fore.append(f['forecast'].astype(float))
            total+=int(f['total'])
    print('approaches',total,flush=True)
    return keys,ix,np.stack(maps),np.stack(fore),np.stack(d)


def summarize(keys,a,v,tag,rows):
    # v dimensions are block, seed, chart/forecast, test, measure.
    byblock=v.sum((1,2))
    u=byblock.sum(0)
    a0=a.mean(0)
    scale=u[:,-1]
    assert scale.min()>0.
    z=a0/(scale/np.prod(v.shape[:3]))[:,None,None]
    ess=scale**2/u[:,-2]
    totals=u[:,:-2]/scale[:,None]
    q=sweep(z);q10=sweep(z,10)
    for i,point in enumerate(BOX.values()):
        x,b=(point-LO-10)//2
        np.testing.assert_allclose(q[:,x,b],totals[:,i],atol=1.e-7)
    # Ranges of top square mass across blocks and independent block
    # checks of the fixed east vs southwest choice. Scores below refer
    # to reranking each block on the centre chosen on the pooled map.
    split=np.stack([sweep(x) for x in a])
    main=[]
    for i,key in enumerate(keys):
        pt,top=peak(q[i]);small,little=peak(q10[i],10)
        x,b=(pt-LO-10)//2
        loc=byblock[:,i,-1]
        test=split[:,i,x,b]*(v.shape[1]*v.shape[2])/loc
        pivot=byblock[:,i,:len(BOX)]/loc[:,None]
        top_by_block=split[:,i].max((1,2))*(v.shape[1]*v.shape[2])/loc
        arg=split[:,i].reshape(len(a),-1).argmax(1)
        points=LO+10+2*np.array(np.unravel_index(arg,q[i].shape)).T
        spread=np.linalg.norm(points-pt,axis=1)
        rows.append([tag,key,*pt,top,*small,little,z[i].sum(),*totals[i],ess[i],
             scale[i]/np.prod(v.shape[:3]),test.min(),test.max(),spread.max(),(test/top_by_block).min(),
             sum(pivot[:,0]>pivot[:,1])])
        if key.startswith('base_descent_gamma_straight_') or (tag!='pooled' and key.endswith('straight_basic') and key.startswith('base_')):
            print(tag,key,pt,'best E B N G %',np.round(np.r_[top,totals[i,:4]]*100,3),
                  'left %',round(100*rows[-1][-6],4),'ESS',int(ess[i]),'spread',round(spread.max(),2))
    print(tag,'min ESS',ess.min(),'max mean clip',totals[:,-1].max())
    return q


def investigate(full,path,noplan):
    keys,ix,a,f,v=full
    rows=[]
    q=summarize(keys,a,v,'pooled',rows)
    for j,name in enumerate(FORECASTS):
        summarize([keys[i] for i in ix],f[:,j],v[:,:,j*2:j*2+2][:,:,:,ix],name,rows)
    if path:
        with open(path,'w',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(['wind','key','s','b','best','s10','b10','best10','grid',*FIELDS[:-2],
                         'ess','retained','min_block','max_block','max_distance','min_relative','Ewins'])
            w.writerows(rows)
    if noplan:return
    groups={x:[] for x in ['plain','close','soft','both','joint','broad','directions']}
    for i,s in enumerate(keys):
        fix,layer,rule,hold,test=s.split('_')
        if layer=='paired':continue
        if rule!='gamma' or hold!='straight':
            if test in ('basic','ring','soft'):groups['directions'].append(i)
            continue
        if test=='basic':groups['plain'].append(i)
        if test in ('ring','inner','outer','at28','shift'):groups['close'].append(i)
        if test in ('soft','softFree'):groups['soft'].append(i)
        if test=='both':groups['both'].append(i)
        if test in ('joint','joint45','ring15'):groups['joint'].append(i)
        if test in ('basic','both','soft','ring','fuel30'):groups['broad'].append(i)
        if test in ('basic','ring','soft'):groups['directions'].append(i)
    for group in groups:
        for k in [1,2,3]:run(keys,groups,q,group,20,k)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    p.add_argument('--skip-plan',action='store_true')
    p.add_argument('--blocks',type=int,default=3)
    z=p.parse_args()
    investigate(load(blocks=z.blocks),z.csv,z.skip_plan)
