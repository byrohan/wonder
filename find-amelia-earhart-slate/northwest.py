"""How much evidential weight would a northwest position report need?

No bearing is imputed. Keep conditional numerators for each clock so the
same hypothetical information can be tested without treating the three
late calls as independent observations.
"""
from pathlib import Path
import csv,time,argparse
import numpy as np
from ladder import (FORECASTS,CASES,FIRST,errors,plan,relocate,populate,sight_groups,
    intercept,ROT,sample_model,train,layers,X_EDGES,Y_EDGES,on_descent,aloft,opportunities,DIR,a)
from orbits import fly
from focus import FROZEN
ROOT=DIR/'northwest'
CLOCK=['1912','1928','1930','2013']
RULES={'forecast':('straight',1.),'partial':('straight',.75),'hold':('wait',1.)}
KINDS=['any','NW','NW45','axis','NW30','west','NE']
SITES={k:FROZEN[k] for k in ['mid','G2','B26','E16','E32']}
OUT=['endNW','endNE','endSW','endSE','sector','westAtCall','NWAtCall','NWAt1930','nearBoth',
     'endE','endN','remaining',*SITES,'core','adaptive','constant']
WINDS=['local','paired','replay','carry']

def paths(k,j,i,n,met,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info);seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    for fix in (['base'] if small else ['base','jupiter','southstar']):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        t,s,accept=intercept(x,est,e)
        high=aloft(x,j,met)
        u=good&accept
        f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
        for mode in WINDS:
            m=sample_model(x[u],high[u],days[u],idx[u],mode)
            p=on_descent(f,m) if m is not None else f
            for tag,(hold,gain) in RULES.items():
                y=fly(*p,'gamma',hold,layer=m,positions=True,gain=gain)
                yield (fix,mode,tag),y,p,size

def score(y,p,view):
    x=p[2];g=p[6]
    sb=y[:,:2];en=sb@ROT
    cell=np.floor((en-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((cell>=0)&(cell<view.shape[::-1])).all(1)
    cov=np.zeros(len(y));cov[inside]=view[cell[inside,1],cell[inside,0]]
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov)
    w=x[:,9:11]*(ok*(1-.9*light)*bak*quiet*(1.-cov))[:,None]
    weights=(w/w.sum(0)).mean(1)
    loc=np.stack([y[:,i:i+2] for i in [37,39,41,23]],axis=1)@ROT
    dist=np.linalg.norm(loc,axis=-1)
    np.testing.assert_allclose(dist[:,[0,1,3]],y[:,6:9],atol=1.e-7)
    east,north=loc.transpose(2,0,1)
    nw=(east<0)&(north>0)
    # NW octant vs the whole quadrant, and an unsigned axis through it.
    theta=np.degrees(np.arctan2(east,north))
    narrow=abs(theta+45.)<22.5
    axis=narrow|(abs(theta-135.)<22.5)
    assert np.all(~narrow|nw)
    masks=np.stack([np.ones(nw.shape,bool),nw,narrow,axis,nw&(dist<=30.),east<0,(east>=0)&(north>0)],axis=2)
    e,n=en.T
    r=dist[:,2]
    near=(r>=10)&(r<=30)&(y[:,8]>=.5*r)&(y[:,8]<=2*r)
    sector=(sb[:,1]>=0)&(n>=0)&(np.linalg.norm(sb,axis=1)<=100.)
    zones=[(abs(sb-pt)<10.).all(1) for pt in SITES.values()]
    indicators=np.column_stack([(e<0)&(n>0),(e>=0)&(n>0),(e<0)&(n<=0),(e>=0)&(n<=0),sector,
            east[:,3]<0,nw[:,3],nw[:,2],near,e,n,g,*zones,(abs(sb-FROZEN['mid'])<6.).all(1),
            (abs(sb-[6.,20.])<[20.,5.]).all(1),(abs(sb-[18.,28.])<[20.,5.]).all(1)])
    q=masks.reshape(len(y),-1)*weights[:,None]
    out=np.column_stack([q.T@indicators,q.sum(0),(q*q).sum(0)]).reshape(len(CLOCK),len(KINDS),-1)
    np.testing.assert_allclose(out[:,:,:4].sum(2),out[:,:,-2],atol=1.e-9)
    np.testing.assert_allclose(out[:,0,-2],1.,atol=1.e-9)
    return out

def simulate(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    file=folder/f'{first}-{count}.npz'
    if file.exists() and not small:return
    met=a.Winds();view=layers()[1]['main'];t=time.monotonic();total=0;rows=[]
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                names=[];vals=[]
                for key,y,p,size in paths(k,j,i,n,met,small):
                    names.append('_'.join(key));vals.append(score(y,p,view))
                if not rows:labels=names
                assert names==labels
                total+=size;rows.append(np.stack(vals))
                print('relay',i,k,j,len(names),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=file.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,values=np.stack(rows),total=total)
    tmp.replace(file);print('complete',file,total,flush=True)

def ratio(z):
    # Solve for joint mass G2 = mid after a factor L on NW rows.
    # Starting with the basic weights, updated mass numerator is
    # base + (L-1)*joint, so normalization cancels from the equality.
    a=z[0,OUT.index('mid')]-z[0,OUT.index('G2')]
    b=z[:,OUT.index('G2')]-z[:,OUT.index('mid')]
    return np.where(a<=0.,1.,np.where(b>0.,1.+a/np.maximum(b,1.e-30),np.inf))

def report(prefix,n=20000):
    data=[];count=0
    for i in [188,192,196,200]:
        with np.load(ROOT/f'n{n}/{i}-4.npz') as f:
            if not data:keys=f['keys'].tolist()
            assert f['keys'].tolist()==keys
            data.append(f['values']);count+=int(f['total'])
    print('approaches',count)
    allv=np.stack(data)
    rows=[]
    for part,a0 in [('all',allv),('first',allv[:2]),('last',allv[2:])]:
        u=a0.mean((0,1))
        for key,vals in zip(keys,u):
            for clock,v in zip(CLOCK,vals):
                levels=ratio(v)
                for j,kind in enumerate(KINDS):
                    z=v[j];prob=z[-2]
                    assert prob>0.
                    ess=prob**2/z[-1]*np.prod(a0.shape[:2])
                    rel=levels[j]
                    cols=z[:-2]/prob
                    mid=OUT.index('mid');nw=OUT.index('G2')
                    mixed=[]
                    for k in [3.,10.,30.]:
                        m=(v[0]+(k-1)*z)/(1.+(k-1)*prob)
                        mixed.extend([m[mid],m[nw]])
                    rows.append([part,key,clock,kind,prob,ess,rel if np.isfinite(rel) else 'never',*mixed,*cols])
    with open(prefix+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['split','case','time','hypothesis','support','ess','tie',
            'mid3','G3','mid10','G10','mid30','G30',*OUT]);w.writerows(rows)
    print('report rows',len(rows))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=188);p.add_argument('--count',type=int,default=4)
    p.add_argument('--n',type=int,default=20000);p.add_argument('--small',action='store_true')
    p.add_argument('--out')
    z=p.parse_args()
    if z.out:report(z.out,z.n)
    else:simulate(z.first,z.count,z.n,z.small)
