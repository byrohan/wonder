"""Summarize the lagged chart and navigation feedback tests."""
import argparse,csv
import numpy as np
import feedback,delays
from feedback import LO,TARGETS,FORECASTS,FIX,MODES,RULES
from skyreport import sweep,peak
from coverage import run


def load(which,blocks=None,n=20000):
    mod,start,size,total=(feedback,78,4,4) if which=='feedback' else (delays,94,6,3)
    data=[];grid=[];count=0
    for i in range(start,start+(blocks or total)*size,size):
        with np.load(mod.ROOT/f'n{n}/{i}-{size}.npz') as f:
            if not data:keys=f['keys'].tolist();ids=f['ids'].tolist()
            assert keys==f['keys'].tolist() and ids==f['ids'].tolist()
            assert f['cols'].tolist()==mod.COLS
            data.append(f['values'].reshape(size,5,2,len(keys),-1))
            grid.append(f['h'].astype(float))
            count+=int(f['total'])
    print(which,'approaches',count,'cases',len(keys),'grids',len(ids),flush=True)
    return keys,ids,np.stack(data),np.stack(grid),mod.COLS


def norm(v):
    return np.divide(v[...,:-2],v[...,[-1]],out=np.zeros_like(v[...,:-2]),where=v[...,[-1]]>0)


def maps(keys,ids,v,g,cols):
    ix=np.array([keys.index(k) for k in ids])
    pooled=v.sum((0,1,2,3))
    avg=pooled[:,-1]/np.prod(v.shape[:4])
    assert avg[ix].min()>0.
    h=g.mean(0)/avg[ix,None,None]
    z=norm(pooled)
    for j,pt in enumerate(TARGETS.values()):
        s,b=(pt-LO)//2
        np.testing.assert_allclose(h[:,s-5:s+5,b-5:b+5].sum((1,2)),z[ix,j],atol=1.e-7)
    return h,z,avg


def summarize(which,raw,path,plan=True):
    keys,ids,v,g,cols=raw
    h,x,left=maps(*raw)
    s=sweep(h)
    split=np.stack([sweep(t) for t in g])
    pool=v.sum((0,1,2,3))
    eff=pool[:,-1]**2/np.maximum(pool[:,-2],1.e-99)
    lookup={k:i for i,k in enumerate(ids)}
    cases={k:i for i,k in enumerate(keys)}
    byfore=norm(v.sum((0,1,3)))
    byseed=norm(v.sum((2,3)))
    fields=['case','optS','optB','peak','grid','minRel','spread','retained','ESS','EbeatsB','EbeatsG',*cols[:-2]]
    compare=which=='feedback'
    if compare:fields+=['sdB']
    else:fields+=['givenFirst','givenSecond','firstScore','secondScore']
    rows=[]
    for i,name in enumerate(keys):
        extra=['']*6
        if name in lookup:
            j=lookup[name]
            coord,best=peak(s[j]);t=split[:,j]
            a,b=(np.array(coord)-LO-10)//2
            choice=t.reshape(len(t),-1).argmax(1)
            pos=LO+10+2*np.array(np.unravel_index(choice,s[j].shape)).T
            extra=[*coord,best,h[j].sum(),(t[:,a,b]/t.max((1,2))).min(),np.linalg.norm(pos-coord,axis=1).max()]
        y=byseed[:,:,i,:]
        win=[int((y[:,:,0]>y[:,:,cols.index(site)]).sum()) for site in ('B26','G')]
        line=[name,*extra,left[i],eff[i],*win,*x[i]]
        if compare:
            line.append(np.sqrt(max(0.,x[i,cols.index('b2')]-x[i,cols.index('b')]**2)))
        else:
            tag=name.rsplit('_',1)[0]+'_'
            pair,one,two=(left[cases[tag+k]] for k in ['plain','one','two'])
            if min(one,two)>0:line.extend([pair/one,pair/two,one,two])
            else:line.extend(['']*4)
        assert len(line)==len(fields)
        if left[i]<=0:
            line[9:9+len(cols)]=['']*len(cols)
        rows.append(line)
    print('min ESS all, plotted',eff.min(),eff[[cases[k] for k in ids]].min(),
          'max clip',x[:,cols.index('clip')].max(),flush=True)
    if path:
        with open(path+'.csv','w',newline='') as stream:
            w=csv.writer(stream);w.writerow(fields);w.writerows(rows)
        with open(path+'-forecasts.csv','w',newline='') as stream:
            w=csv.writer(stream);w.writerow(['forecast','case','average',*TARGETS])
            for j,forecast in enumerate(FORECASTS):
                mass=v[:,:,j,:,:,-1].mean((0,1,2))
                for name in ids:
                    i=cases[name]
                    if not name.startswith('base_'):continue
                    w.writerow([forecast,name,mass[i],*byfore[j,i,:len(TARGETS)]])
    if compare:
        for wind in MODES:
            for rule in RULES:
                group=[k for k in ids if k.endswith(f'_{wind}_{rule}_basic')]
                if not group:continue
                ix=[cases[k] for k in group];a=s[[lookup[k] for k in group]]
                score=(a/a.max((1,2))[:,None,None]).min(0)
                coord,rel=peak(score)
                pos=(np.array(coord)-LO-10)//2
                mass=a[:,pos[0],pos[1]]
                subset=[cols.index(k) for k in ('shot','capped','b','g','jointPair')]
                print('rule',wind,rule,coord,'eff, mean %, shots caps %, b, time, pair %',
                      np.round(np.r_[100*rel,100*mass.mean(),x[ix][:,subset].mean(0)*[100,100,1,1,100]],3))
        groups={k:[] for k in ['new','steer','observed','ideal','clock','position','mixed','all']}
        for i,key in enumerate(ids):
            fix,mode,rule,test=key.split('_')
            if test=='basic':
                if rule in ['open','zero','drift','fixwind','damped']:groups['steer'].append(i)
                if rule in ['shared','fresh','hourly','partial','toward']:groups['new'].append(i)
                if rule in ['consistent','several','toward5']:groups['ideal'].append(i)
                if rule in ['open','zero','schedule','clock','slow','fast']:groups['clock'].append(i)
                if rule in ['open','zero','drift','fixwind','damped','shared','fresh','hourly','partial','toward']:
                    groups['position'].append(i)
                    if mode!='carry':groups['observed'].append(i)
            if test in ['basic','statute','near','joint']:
                groups['mixed'].append(i)
            groups['all'].append(i)
    else:
        for label in ['mi','nm']:
            for k in delays.CLOCKS:
                suffix=f'_{k}_{label}_plain'
                for cat in ['take','skip']:
                    ix=[j for j,name in enumerate(keys) if name.endswith(suffix) and ('_'+cat+'_') in name and name.startswith('base_')]
                    extra=np.array([r[-4:] for j,r in enumerate(rows) if j in ix],float)
                    print('support',label,cat,k,'mean pair / first / second / givenFirst / givenSecond / rank 1',
                          np.round(np.r_[left[ix].mean(),extra.mean(0)[[2,3,0,1]]],4),
                          sum(left[i]>=max(left[cases[keys[i].replace('_'+k+'_'+label+'_plain','_'+z+'_'+label+'_plain')]]
                                           for z in delays.CLOCKS) for i in ix))
        groups={k:[] for k in ['now','hour','half','full','regional','near','both']}
        for i,name in enumerate(ids):
            fix,update,mode,lag,unit,test=name.split('_')
            groups['both'].append(i)
            if test=='plain':
                if lag in ('now','hour','half'):groups[lag].append(i)
                groups['full'].append(i)
                if mode!='carry':groups['regional'].append(i)
            else:groups['near'].append(i)
    if plan:
        for name,ix in groups.items():
            for k in [1,2,3]:
                run(ids,groups,s,name,20,k)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('which',choices=['feedback','delays'])
    p.add_argument('--blocks',type=int)
    p.add_argument('--out')
    p.add_argument('--skip-plan',action='store_true')
    z=p.parse_args()
    summarize(z.which,load(z.which,z.blocks),z.out,not z.skip_plan)
