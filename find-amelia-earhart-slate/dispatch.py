"""What if the last call was followed by a change of plan?

Use the same approach positions, forecasts, strength limits and paired
endurance as NIGHT. Test separately how often an ideal intercept is
possible vs what a navigator with an estimated position would achieve.
"""
from functools import lru_cache
import numpy as np
import ctypes as ct
import subprocess,argparse,os,time
from pathlib import Path
from orbits import (AREA,FORECASTS,a,inputs,fly,ROT,weather,opportunities,Chart,BOX)
from arrive import fuel,CURRENT
from sea import H
from offshore import expanded

OUT=AREA.parent/'diversions'
# R95 locations in lat and east longitude. These are island reference
# points for sensitivity tests, not surveyed boundaries or landing areas.
SITES={'Howland':(.8067,183.3833),'Baker':(.195,183.5217),
       'McKean':(-3.595,185.875),'Gardner':(-4.675,185.483),'Canton':(-2.81,188.28),
       'Hull':(-4.51,187.83),'Arorae':(-2.63,176.82),'Nikunau':(-1.35,176.45),
       'Tamana':(-2.50,175.98),'Beru':(-1.33,176.00),'Tabiteuea':(-1.35,174.80),
       'Tarawa':(1.42,173.00)}
TARGETS=(np.asarray(list(SITES.values()))[:,::-1]-H)*60@ROT.T
DESTINATIONS=[('lineS',-157,0),('lineN',-337,0),('west',-270,0),('back',-258,0)]
for title in ['Nikunau','Arorae','Gardner','McKean','Baker']:
    for exact in [0,1]:
        DESTINATIONS.append((title+('Ideal' if exact else ''),list(SITES).index(title),exact))
SHAPE=(400,400)
LO=np.array([-800,-800])
ANALYZE={'lineS','lineN','west','back','Gardner','Nikunau'}
ENERGY=['nominal','higher','lower','reserve']


@lru_cache(None)
def kernel():
    OUT.mkdir(parents=True,exist_ok=True)
    dest=(OUT/f'divert{os.getpid()}.so').resolve()
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','divert.cpp','-o',str(dest)],check=True)
    fn=ct.CDLL(str(dest)).divert
    dest.unlink()
    fn.argtypes=[ct.c_int]*4+[ct.c_double]+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*7
    fn.restype=ct.c_int
    return fn


def branch(k,y,x,g,id_,perfect,step=.05):
    pred=-FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    out=np.empty((len(y),6+len(SITES)))
    assert y.shape[1]==37 and x.shape[1]==39
    buf=[np.ascontiguousarray(v,dtype=float) for v in [TARGETS,expanded(),pred,y,x,g]]
    rc=kernel()(len(x),id_,perfect,len(SITES),step,*buf,out)
    assert rc==0 and np.isfinite(out).all(),rc
    return out


def states(k,j,i,n,met,small=False):
    for key,law,f,d,raw in inputs(k,j,30038+i*1231+j,i,n,met,allfuel=True):
        if key not in ('base','southstar') or law!='emp':continue
        x=f[2];g=f[6]
        f[6]=np.zeros(len(x))
        for hold in (['straight'] if small else ['straight','wait']):
            y=fly(*f,'gamma',hold)
            valid,_,_,_,_,_=opportunities(y,None,f[6],np.zeros(len(x)))
            yield key,hold,x[valid],y[valid],g[valid],raw
        if small:break


def treatments(g):
    yield 'nominal',g[:,0]
    yield 'higher',g[:,1]
    yield 'lower',g[:,2]
    yield 'reserve',np.maximum(0,g[:,0]-15)-1*(g[:,0]<0)


def summarize(y,x,g,de,chart,raw):
    z=de[:,:2];distance=np.linalg.norm(z,axis=1)
    visit=de[:,6:]
    anyone=visit.min(1)
    far=visit[:,2:].min(1)
    # Before any island-visibility discount on the extra leg. Measure
    # geographic opportunity. Keep nominal observed approach filters.
    empty=np.zeros(len(y),bool)
    ok,light,_,bak,silent,_=opportunities(y,None,g,empty)
    w=ok[:,None]*(1-.9*light[:,None])*bak[:,None]*x[:,9:11]
    gray=chart.mask(*(z@ROT).T)
    # For projected sea endpoints remove the 10 NM post-call
    # encounters with *any* of the listed reference points as a stress test.
    # The comparison also reports results without this cull.
    tests={'entry':np.ones(len(y)),'silence':silent,
           'sea':silent*(anyone>=10)*(1-.9*gray)}
    value={name:(np.abs(z-pt)<10).all(1) for name,pt in BOX.items()}
    value.update(dict(nearHowland=distance<87,over100=distance>100,over200=distance>200,
        over300=distance>300,over400=distance>400,west200=(z@ROT)[:,0]<-200,
        radius=distance,fuelMinutes=g,censored=g==259,early=g<62,
        clip=de[:,2]>0,bankMins=de[:,5],post5=anyone<5,post10=anyone<10,
        post20=anyone<20,other10=far<10,other20=far<20,close157=np.abs(z[:,1])<20))
    for name,h in zip(SITES,visit.T):
        value[name+'10']=h<10
        value[name+'20']=h<20
    table=np.column_stack(list(value.values())).T*1.
    fields=[*value,'passed','ess']
    for variant,scale in tests.items():
        z0=w*scale[:,None]
        den=z0.sum(0)
        if (den<=0).any():
            # A perfect path back to Baker can hit it in all flights.
            yield variant,None,fields,None
            continue
        prob=z0/den
        v=np.vstack((table@prob,den/raw,1./(prob*prob).sum(0))).T
        yield variant,v,fields,prob.mean(1)


def simulate(k,j,i,n,met,chart,small=False):
    for fix,hold,x,y,g,raw in states(k,j,i,n,met,small):
        for burn,minutes in treatments(g):
            good=minutes>=0
            f,r,tm=x[good],y[good],minutes[good]
            for name,id_,perfect in DESTINATIONS:
                de=branch(k,r,f,tm,id_,perfect)
                for case,values,cols,p in summarize(r,f,tm,de,chart,raw):
                    if perfect and case=='sea':continue
                    if name=='Baker' and case=='sea':continue
                    assert p is not None,(k,j,i,fix,hold,burn,name,case)
                    h=None
                    if name in ANALYZE and case=='sea' and (fix=='base' or burn=='nominal'):
                        loc=np.floor((de[:,:2]-LO)/4).astype(int)
                        keep=((loc>=0)&(loc<SHAPE)).all(1)
                        index=loc[keep,0]*SHAPE[1]+loc[keep,1]
                        h=np.bincount(index,weights=p[keep],minlength=np.prod(SHAPE)).reshape(SHAPE)
                    yield '_'.join([fix,hold,burn,name,case]),values,cols,h


def run(first,count,n,small=False):
    folder=OUT/f'{n}_{int(small)}'
    folder.mkdir(exist_ok=True,parents=True)
    met=a.Winds();chart=Chart();start=time.monotonic()
    for i in range(first,first+count):
        path=folder/f'{i}.npz'
        if path.exists():continue
        tables=[];maps={}
        for k in FORECASTS:
            for j in (0,1):
                tmp=[];names=[]
                for key,v,fields,m in simulate(k,j,i,n,met,chart,small):
                    names.append(key);tmp.append(v)
                    if m is not None:
                        if key not in maps:maps[key]=m/10
                        else:maps[key]+=m/10
                if not tables:ids=names
                assert ids==names
                tables.append(np.stack(tmp))
                print('dispatch',i,k,j,len(ids),round(time.monotonic()-start,1),flush=True)
        p=path.with_suffix('.part.npz')
        np.savez_compressed(p,ids=ids,fields=fields,values=np.stack(tables),
            names=list(maps),maps=np.stack(list(maps.values())).astype('f'))
        p.replace(path)
        print('done',i,round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    k=p.parse_args()
    run(k.first,k.count,k.n,k.small)
