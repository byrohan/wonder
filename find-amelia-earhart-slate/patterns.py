"""Compare the stepped search paths and end times on disjoint seed sets."""
import argparse,csv
import numpy as np
import ladder,endtime
from ladder import LO,FROZEN
from skyreport import sweep,peak
from coverage import run


def read(which,blocks=4,n=20000):
    mod,start,size=(ladder,128,4) if which=='ladder' else (endtime,144,3)
    data=[];grid=[];count=0
    for i in range(start,start+blocks*size,size):
        with np.load(mod.ROOT/f'n{n}/{i}-{size}.npz') as f:
            if not data:keys=f['keys'].tolist();ids=f['ids'].tolist()
            assert keys==f['keys'].tolist() and ids==f['ids'].tolist()
            assert f['cols'].tolist()==mod.COLUMNS
            data.append(f['values'].reshape(size,5,2,len(keys),-1))
            grid.append(f['h'].astype(float))
            count+=int(f['total'])
    v=np.stack(data);h=np.stack(grid)
    assert np.isfinite(v).all() and np.isfinite(h).all() and h.min()>=0
    print(which,'approaches',count,'cases',len(keys),'grids',len(ids),flush=True)
    return keys,ids,v,h,mod.COLUMNS


def maps(raw):
    keys,ids,v,h,cols=raw
    ix=np.array([keys.index(k) for k in ids])
    weights=v.sum((0,1,2,3))
    avg=weights[:,-1]/np.prod(v.shape[:4])
    ess=weights[:,-1]**2/np.maximum(weights[:,-2],1.e-90)
    x=np.divide(weights[:,:-2],weights[:,[-1]],out=np.full_like(weights[:,:-2],np.nan),
                where=weights[:,[-1]]>0)
    assert avg[ix].min()>0.
    maps=h.mean(0)/avg[ix,None,None]
    first=h[:2].mean(0)/v[:2].mean((0,1,2,3))[ix,-1,None,None]
    last=h[-2:].mean(0)/v[-2:].mean((0,1,2,3))[ix,-1,None,None]
    print('min plotted ESS',ess[ix].min(),'max grid weight',maps.sum((1,2)).max())
    assert maps.sum((1,2)).max()<1.00001
    for j,pt in enumerate(FROZEN.values()):
        s,b=(pt-LO)//2
        np.testing.assert_allclose(maps[:,s-5:s+5,b-5:b+5].sum((1,2)),x[ix,j],atol=1.e-7)
    s,b=(FROZEN['mid']-LO)//2
    np.testing.assert_allclose(maps[:,s-3:s+3,b-3:b+3].sum((1,2)),x[ix,cols.index('common')],atol=1.e-7)
    return maps,x,avg,ess,first,last


def groups(which,ids):
    d={}
    for j,k in enumerate(ids):
        def add(group):d.setdefault(group,[]).append(j)
        if which=='ladder':
            fix,mode,rule,test=k.split('_')
            add(test)
            if rule=='line':add('line_'+test)
            if rule.startswith('east'):add('east_'+test)
            if rule.startswith('west'):add('west_'+test)
            if rule.startswith(('east','west')):
                add('step_'+test)
                if mode!='carry':add('regional_'+test)
        else:
            mode,route,clock,test=k.split('_')
            add(clock+'_'+test)
            if clock in ['call','soon']:
                add('prompt_'+test)
                if mode!='carry':add('regional_'+test)
            if clock in ['half','later']:add('long_'+test)
            if clock in ['call','soon','half','later']:add('fixed_'+test)
            if clock in ['linked','high']:add('fuel_'+test)
        add('all')
    return d


def write(which,raw,prefix,plans):
    keys,ids,v,h,cols=raw
    m,x,avg,ess,first,last=maps(raw)
    A,B,C=map(sweep,[m,first,last])
    lookup={k:i for i,k in enumerate(ids)}
    head=['case','retained','ESS','sBest','bBest','peak','grid','firstS','firstB','retestMass','retestFraction',
          'spread',*cols[:-2]]
    rows=[]
    for j,k in enumerate(keys):
        extra=['']*9
        if k in lookup:
            n=lookup[k]
            pos,val=peak(A[n])
            p,_=peak(B[n]);q,bench=peak(C[n])
            ix=(np.array(p)-LO-10)//2
            r=C[n][tuple(ix)]
            extra=[*pos,val,m[n].sum(),*p,r,r/bench,np.linalg.norm(np.subtract(p,q))]
        row=[k,avg[j],ess[j],*extra,*x[j]]
        if avg[j]<=0:row[-x.shape[1]:]=['']*x.shape[1]
        assert len(row)==len(head)
        rows.append(row)
    if prefix:
        with open(prefix+'.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(head);w.writerows(rows)
    print('case count zero',sum(avg==0),'smallest nonzero',avg[avg>0].min())
    g=groups(which,ids)
    rows=[]
    for name,ix in g.items():
        single=A[ix]
        best=single.max((1,2))[:,None,None]
        def choose(z):
            return peak((z/z.max((1,2))[:,None,None]).min(0))
        pos,eff=choose(single)
        s,b=(np.array(pos)-LO-10)//2
        mm=single[:,s,b]
        (u,v),_=choose(B[ix])
        i,j=(np.array([u,v])-LO-10)//2
        w=C[ix,i,j];ratio=w/C[ix].max((1,2))
        loc,floor=peak(single.min(0))
        assert abs((mm/best.ravel()).min()-eff)<1.e-9
        row=[name,len(ix),*pos,eff,*np.percentile(mm,[0,50,100]),u,v,ratio.min(),w.min(),*loc,floor]
        rows.append(row)
        print('GROUP',name,len(ix),*pos,'eff range retest %',np.round(100*np.r_[eff,mm.min(),mm.max(),ratio.min()],3),
              'absolute',loc,round(100*floor,3),flush=True)
    if prefix:
        with open(prefix+'-areas.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['group','models','s','b','relativeMin','low','median','high',
                'firstS','firstB','retestFraction','retestMin','absoluteS','absoluteB','absoluteMin'])
            w.writerows(rows)
    if plans:
        use=['basic','radio','heading','regional_radio','all'] if which=='ladder' else [
             'prompt_radio','prompt_exclude','fixed_radio','fuel_radio','all']
        for name in use:
            for k in [2,3]:run(ids,g,A,name,20,k)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('which',choices=['ladder','endtime'])
    p.add_argument('--blocks',type=int,default=4)
    p.add_argument('--out')
    p.add_argument('--skip-plan',action='store_true')
    a=p.parse_args()
    write(a.which,read(a.which,a.blocks),a.out,not a.skip_plan)
