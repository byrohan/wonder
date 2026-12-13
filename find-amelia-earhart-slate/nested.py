"""What is lost by narrowing to one small square?

Select on the joint family of SCALE. Retest at the same locations on
9 and 45 regional cases using separate halves of the simulation record.
All areas are approximate, and no model has historical odds attached.
"""
import argparse,csv
import numpy as np
from focus import LO,SHAPE
from focus_report import load
from chart_scale import Chart,ROOT,compare,sweep,coordinates
from gaps26 import raster,ROT


def smallmaps():
    with np.load(ROOT/'waitt_lines.npz') as f:c=f['data'].astype(float)
    cases=compare(Chart(),c,None)
    return {key:r for key,r in cases.items() if not key[-1].endswith('carry')}


def groups():
    keys,ids,_,v,h,_=load()
    for group in ['steady','adjusted','forecastCarry','all']:
        ix=[]
        for i,k in enumerate(ids):
            fix,mode,policy,setting=k.split('_')
            if setting!='basic':continue
            if group in ['steady','adjusted'] and mode=='carry':continue
            if group in ['steady','forecastCarry'] and policy!='open':continue
            ix.append(i)
        for first,second,name in [(slice(0,2),slice(2,None),'first'),(slice(2,None),slice(0,2),'last')]:
            x,y=[dict((ids[i],h[sel,i].mean(0)/v[sel,:,:, :,keys.index(ids[i]),-1].mean()) for i in ix)
                 for sel in (first,second)]
            assert all(j.sum()<1.00001 for j in [*x.values(),*y.values()])
            yield group,name,x,y


def solve(cases,r):
    z=np.ones(tuple(np.array(SHAPE)-2*r+1))
    maxs=[]
    for key,m in cases.items():
        _,best,s=sweep(m,r)
        z=np.minimum(z,s/best);maxs.append(best)
    ix=np.stack(np.indices(z.shape),axis=-1)+LO+r
    sub=(np.abs(ix-[13,24])<=[20-r,5-r]).all(2)
    results={}
    for tag,mask in [('free',True),('inside',sub)]:
        select=np.where(mask,z,-np.inf)
        j=np.unravel_index(select.argmax(),z.shape)
        results[tag]=(ix[j],z[j])
    return results,np.array(maxs)


def mass(cases,pt,r,den):
    i,j=pt-LO
    v=np.array([m[i-r:i+r,j-r:j+r].sum() for m in cases.values()])
    return [v.min(),np.median(v),v.max(),(v/den).min()]


def report():
    joint=smallmaps()
    assert len(joint)==150
    rows=[];picks={}
    mask,x,y,step=raster(3600)
    def area(pt,r):
        east,north=pt@ROT
        t=np.where(abs(y-north)<r*1.5)[0];u=np.where(abs(x-east)<r*1.5)[0]
        sb=np.stack(np.meshgrid(x[u],y[t]),-1)@ROT.T
        use=(abs(sb-pt)<r).all(2)
        assert abs(use.sum()*step**2-4*r*r)<.1
        return (mask[np.ix_(t,u)][use]>0).mean()
    for r in [5,4,3,2]:
        opt,den=solve(joint,r)
        for tag,(pt,eff) in opt.items():
            v=mass(joint,pt,r,den)
            assert abs(v[-1]-eff)<1.e-10
            picks[r,tag]=pt
            rows.append(['joint','pool',len(joint),r*2,tag,*pt,*coordinates(pt),area(pt,r),*v])
            print('joint',r*2,tag,pt,np.round(coordinates(pt),5),'NOAA, weight and relative %',
                  np.round(100*np.array(rows[-1][-5:]),4),flush=True)
    for group,name,train,test in groups():
        for r in [5,4,3,2]:
            select,_=solve(train,r)
            _,den=solve(test,r)
            for tag in ('free','inside'):
                for kind,pt in [('joint'+tag,picks[r,tag]),('split'+tag,select[tag][0])]:
                    v=mass(test,pt,r,den)
                    rows.append([group,name,len(test),r*2,kind,*pt,*coordinates(pt),area(pt,r),*v])
                    if r==5:print(group,name,kind,pt,np.round(100*np.array(v),3))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
    vals=report()
    with open(a.out+'.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('family train cases side choice s b lat lon depthColor low median high relative'.split())
        w.writerows(vals)
