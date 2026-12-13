"""Value of a possible clue under competing steering rules.

Extends Wonder R365 and R369. No actual bearing measurement is assumed.
Keep the whole seed and all its replayed weather together in validation.
"""
import argparse,time
import numpy as np
from ladder import (FORECASTS,CASES,FIRST,errors,plan,relocate,populate,sight_groups,intercept,
    ROT,sample_model,train,layers,X_EDGES,Y_EDGES,on_descent,aloft,opportunities,
    LO,SHAPE,MODES,DIR,a,ladder)
from orbits import fly
from feedback import model,SHOT
from skyreport import sweep,peak,coordinates
import csv

ROOT=DIR/'clues'
COURSES=['open','hold','fixwind','fresh','east8','east16','west8','west16']
NAMES=dict(none=1,route=8,weather=3,forecast=5,first=2,halfNS=2,halfEW=2,move=3,
    octant30=8,octant13=8,range30=8,range13=8,endurance=8,axis13=4,
    sideB=2,sideS=2,rangePair=9,sidePair=4,zoom=16)
START=np.cumsum([0,*NAMES.values()])
BRANCHES=['reversal','step']
FILTERS=['basic','near']


def labels(y,pt,g,mode,route,k):
    end=y[:,23:25]@ROT
    second=pt@ROT
    def sector(v):
        heading=np.arctan2(*v.T)
        return np.floor(heading*4/np.pi+.5).astype(int)%8
    a=sector(end);b=sector(second)
    ns=end[:,1]>0;ew=end[:,0]>0
    diff=end[:,0]-second[:,0]
    r=np.linalg.norm(pt,axis=1)
    v=np.floor(y[:,8]/(87./8)).astype(int).clip(0,7)
    w=np.floor(r/(87./8)).astype(int).clip(0,7)
    fuel=np.floor(g/15).astype(int).clip(0,7)
    z=np.digitize(r,[20,40])*3+np.digitize(y[:,8],[20,40])
    side=(second[:,1]>0)*2+ns
    rows=np.stack(np.broadcast_arrays(0,COURSES.index(route),MODES.index(mode),list(FORECASTS).index(k),
                   y[:,25]>0,ns,ew,np.digitize(diff,[-10,10]),b,a,w,v,fuel,a%4,
                   y[:,24]>0,y[:,23]>0,z,side,a*2+(g>=60)),axis=1).astype(int)
    assert np.all((rows>=0)&(rows<np.array(list(NAMES.values()))))
    return rows+START[:-1]


def branch(i,k,j,n,met,atlas,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info);seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    extent=rng.uniform(20.,50.,size)
    q=CASES['base']
    x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
    good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
    t,s,accept=intercept(x,est,e)
    high=aloft(x,j,met)
    u=good&accept
    f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
    cmd=np.empty((u.sum(),5))
    cmd[:,0]=np.where(s[u]>=0,-1.,1.)
    cmd[:,1]=extent[u];cmd[:,3:]=0.
    draw=np.empty((u.sum(),z.shape[1]-1,2))
    rg=np.random.default_rng(seed+657)
    draw[:,:,1]=rg.normal(size=draw.shape[:2])*3.
    draw[:,:,0]=rg.choice(SHOT,size=draw.shape[:2])*rg.choice([-1.,1.],size=draw.shape[:2])
    for mode in MODES:
        m=sample_model(x[u],high[u],days[u],idx[u],mode)
        p=on_descent(f,m) if m is not None else f
        for route in COURSES:
            category=int(COURSES.index(route)>=4)
            if route in ['open','hold']:
                y=fly(*p,'gamma','straight' if route=='open' else 'wait',layer=m,positions=True)
                pt=y[:,41:43]
            elif category==0:
                y=model(p,m,draw,route,save_xy=True)
                # The extended kernel saves both coordinates at 19:30.
                pt=y[:,32:34]
                np.testing.assert_allclose(y[:,26],np.linalg.norm(pt,axis=1),atol=1.e-6)
            else:
                cmd[:,2]=int(route[4:])*(1 if route.startswith('east') else -1)
                y=ladder(p,m,cmd);pt=y[:,27:29]
            sb=y[:,:2]
            cell=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
            inside=((cell>=0)&(cell<atlas.shape[::-1])).all(1)
            cov=np.zeros(len(y));cov[inside]=atlas[cell[inside,1],cell[inside,0]]
            ok,light,_,bak,quiet,_=opportunities(y,None,p[6],cov)
            base=ok*quiet*(1.-.9*light)*bak*(1.-cov)
            r=np.linalg.norm(pt,axis=1)
            near=(r>=10)&(r<=30)&(y[:,8]>=.5*r)&(y[:,8]<=2.*r)
            w=p[2][:,9:11]*base[:,None]
            w=(w/w.sum(0)).mean(1)
            weights=np.stack([w,w*near])
            tag=labels(y,pt,p[6],mode,route,k)
            xy=np.floor((sb-LO)/2).astype(int)
            use=((xy>=0)&(xy<SHAPE)).all(1)&(w>0)
            cell=xy[use,0]*SHAPE[1]+xy[use,1]
            yield category,cell,weights[:,use],tag[use],weights.sum(1),size


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    path=folder/f'{first}-{count}.npz'
    if path.exists() and not small:return
    met=a.Winds();view=layers()[1]['main']
    shape=(2,2,int(START[-1]),*SHAPE)
    hist=np.zeros(shape,dtype=float)
    den=np.zeros((2,2))
    t=time.monotonic();total=0
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                for cat,c,w,tag,allw,size in branch(i,k,j,n,met,view,small):
                    for m in range(2):
                        # Scatter the same flight across the clue partitions.
                        row=hist[cat,m].reshape(len(hist[cat,m]),-1)
                        np.add.at(row,(tag,c[:,None]),w[m,:,None])
                    den[cat]+=allw
                total+=size
                print('clues',i,k,j,total,den[0,0],round(time.monotonic()-t,1),flush=True)
                if small:
                    verify(hist,den)
                    return
    verify(hist,den)
    tmp=path.with_suffix('.part.npz')
    np.savez_compressed(tmp,h=hist.astype('f'),den=den,total=total)
    tmp.replace(path)
    print('complete',path,total,round(time.monotonic()-t,1),flush=True)


def verify(h,d):
    for j,name in enumerate(NAMES):
        np.testing.assert_allclose(h[:,:,START[j]:START[j+1]].sum(2),h[:,:,0],rtol=3.e-6,atol=1.e-9)
    assert (h[:,:,0].sum((2,3))<=d+1.e-7).all()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=156)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
