"""Does the eastern low-altitude advantage survive the radio and holding tests?

Use the same flight seeds as CIRCLES and replace only the post-intercept
weather discrepancy. Assessment cases differ on the same trajectories.
"""
import numpy as np
from orbits import inputs,fly,FORECASTS,a,BOX,Chart,SHAPE,LO,evidence
from altitude import aloft,scenario,train,DIR
from profile_run import POINTS,fields,CASES
from altitude import SQUARES
from skyreport import peak,sweep,robust
import argparse,csv,time

HOME=DIR/'coupled'
FILTER=['plain','closest','jointSort','noQuiet','noChart','onYou','onLine','cap60','loose']
TARGETS={**SQUARES,'E14':(14,24),'Enew':(16,24),'W':(14,-54),'inside':(2,-14)}
RULES=['gamma','near','plan']
HOLDS=['straight','three','wait','late']
SELECT=['plain','closest','jointSort','noQuiet','noChart']


def test(f,d,chart,y):
    v=evidence(y,f[6],d,chart)
    u=np.stack([v[k] for k in FILTER],axis=1)
    weights=u[:,:,None]*f[2][:,None,9:11]
    total=weights.sum(0)
    assert total.min()>0
    weights/=total
    q=weights.mean(2)
    cell=np.floor((y[:,:2]-LO)/2).astype(int)
    keep=((cell>=0)&(cell<SHAPE)).all(1)
    loc=cell[keep,0]*SHAPE[1]+cell[keep,1]
    values=[(abs(y[:,:2]-p)<10).all(1) for p in TARGETS.values()]
    data=np.column_stack([*values,y[:,13]>0,y[:,25]>0,y[:,16],y[:,6],y[:,7],y[:,8],y[:,33]])
    res=q.T@data
    for j,rule in enumerate(FILTER):
        g=None
        if rule in SELECT:
            g=np.bincount(loc,weights=q[keep,j],minlength=np.prod(SHAPE)).reshape(SHAPE)
            for k,pt in enumerate(TARGETS.values()):
                x,z=(pt-LO)//2
                assert abs(g[x-5:x+5,z-5:z+5].sum()-res[j,k])<1.e-9
        yield rule,g,np.r_[res[j],1./(weights[:,j]**2).sum(0).max()]


def simulate(k,j,i,n,met,chart,small):
    rng=np.random.default_rng(332617+307*i+j)
    for key,law,f,d,raw in inputs(k,j,30038+i*1231+j,i,n,met):
        x=f[2]
        idx=rng.integers(len(train()[1]),size=len(x))
        model=scenario(x,aloft(x,j,met),idx,'paired')
        if small and key!='base':continue
        for rule in RULES:
            for hold in HOLDS:
                y=fly(*f,rule,hold,layer=model)
                if small:
                    off=fields(len(x),i+j,CASES[0],x)
                    ref=fly(*f,rule,hold)
                    b=fly(*f,rule,hold,layer=off)
                    np.testing.assert_allclose(ref,b,atol=1.e-9,rtol=0.)
                    fine=fly(*f,rule,hold,True,model)
                    # A signed coordinate of the nearest visit (column 3)
                    # can jump between near-tied visits. It is not used.
                    use=[0,1,2,4,5,6,7,8,26,27,28,29,32,33]
                    err=np.abs(y[:,use]-fine[:,use]).max()
                    delta=np.abs(evidence(y,f[6],d,chart)['plain']-evidence(fine,f[6],d,chart)['plain'])
                    print('raw weight mean change',delta.mean(),'max',delta.max(),flush=True)
                    print('control and refinement',rule,hold,err,flush=True)
                    assert err<.1
                for label,m,s in test(f,d,chart,y):
                    yield '_'.join([key,law,rule,hold,label]),m,s


def run(first,count,n,small=False):
    folder=HOME/f'{n}_{int(small)}'
    folder.mkdir(parents=True,exist_ok=True)
    chart=Chart();met=a.Winds()
    start=time.monotonic()
    for i in range(first,first+count):
        path=folder/f'{i}.npz'
        if path.exists():continue
        grids={};data=[]
        for k in FORECASTS:
            for j in (0,1):
                labels=[];v=[]
                for label,m,s in simulate(k,j,i,n,met,chart,small):
                    labels.append(label);v.append(s)
                    if m is not None:
                        if label in grids:grids[label]+=m/10
                        else:grids[label]=m/10
                if not data:names=labels
                assert names==labels
                data.append(np.stack(v))
                print('coupled',i,k,j,len(names),round(time.monotonic()-start,1),flush=True)
        tmp=path.with_suffix('.part.npz')
        np.savez_compressed(tmp,grids=list(grids),h=np.stack(list(grids.values())).astype('f'),
            values=np.stack(data),names=names,cols=[*TARGETS,'clip','north','turns','r1','r2','r3','windB','ess'])
        tmp.replace(path)
        print('done',i,round(time.monotonic()-start,1),flush=True)


def load(first,count,n,small=False):
    folder=HOME/f'{n}_{int(small)}'
    data=[]
    for i in range(first,first+count):
        with np.load(folder/f'{i}.npz') as f:
            if i==first:
                keys=f['names'].tolist();fields=f['cols'].tolist();ids=f['grids'].tolist()
                maps=np.zeros_like(f['h'],dtype=float)
            assert keys==f['names'].tolist() and fields==f['cols'].tolist() and ids==f['grids'].tolist()
            v=f['values']
            assert v[:,:,-1].min()>0
            data.append(v.mean(0));maps+=f['h'].astype(float)/count
    return keys,fields,ids,maps,np.stack(data)


def report(keys,fields,ids,maps,data,path):
    # y[33] is the net b displacement in NM during a hold.
    fields=['holdShiftB' if key=='windB' else key for key in fields]
    a=sweep(maps);v=data.mean(0)
    runs=np.array([keys.index(s) for s in ids])
    for i,pt in enumerate(TARGETS.values()):
        x,y=(pt-LO-10)//2
        np.testing.assert_allclose(a[:,x,y],v[runs,i],atol=1.e-8)
    print('cases',len(keys),'peak clips',v[:,fields.index('clip')].max(),'min ESS',data[:,:,-1].min())
    rows=[]
    for i,key in enumerate(keys):
        extra=['']*4
        if key in ids:
            j=ids.index(key)
            pt,best=peak(a[j]);extra=[*pt,best,maps[j].sum()]
        rows.append([key,*extra,*v[i]])
    if path:
        with open(path,'w',newline='') as f:
            w=csv.writer(f);w.writerow(['name','s','b','best','grid',*fields]);w.writerows(rows)
    for r in RULES:
        for hold in HOLDS:
            for policy in [[k for k in SELECT if k!='noChart'],['plain'],['closest']]:
                ix=[j for j,k in enumerate(ids) if k.split('_')[2:4]==[r,hold]
                    and k.split('_')[-1] in policy and '_emp_' in k]
                p=robust(a,ix)
                print(r,hold,'basic+' if len(policy)>1 else policy[0],'point',p[0],
                     'rel,low,high %',np.round(100*np.array(p[1:]),3),
                     'BNeg %',np.round(100*v[runs[ix],:4].mean(0),3))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--small',action='store_true')
    p.add_argument('--csv')
    k=p.parse_args()
    run(k.first,k.count,k.n,k.small)
    report(*load(k.first,k.count,k.n,k.small),k.csv)
