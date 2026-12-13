"""Out-of-sample retest with new draws AND new weather-day resampling.

Estimate 1 NM histograms for all direct, sign-balanced, banked cases,
and 1 NM / half hour release histories for the fixed candidate squares.
The 13 model cases share simulated histories, never treated as 13 votes.
"""
import numpy as np
import argparse,time
import course_run as c
from course_run import (a,CASES,SPECS,ROT,FORECASTS,populate,plan,errors,
      sight_groups,relocate,intercept,simulate,opportunities,Chart)
from starlines import FIRST,ROOT
from sight import SHAPE,LO
from sea import H

PICKS={'B26':(-48,-26),'N28':(72,-28),'N34':(58,-34),'east':(14,22),
       'B20':(-48,-20),'G':(88,-12),'N26':(78,-26),'S22':(-50,-22),'N18':(80,-18)}
SMALL={'sw':(-43,-25),'nw':(71,-23),'old':(-43,-19)}
OUT=ROOT/'holdout'
KEYS=[key for key,q in CASES.items() if q.goal==0]
assert len(KEYS)==13


def release(hist,sb,g,w,picks=PICKS):
    for i,pt in enumerate(picks.values()):
        use=(abs(sb-pt)<10).all(1)
        x,y=np.floor(sb[use]-pt+10).astype(int).T
        cell=x+20*y
        delay=g[use]/30.
        j=np.floor(delay).astype(int)
        assert j.max(initial=0)<9
        np.add.at(hist[i],(j,cell),w[use]*(j+1-delay))
        np.add.at(hist[i],(j+1,cell),w[use]*(delay-j))


def initial(k,j,i,n,met,keys=KEYS):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    seed=30038+i*1231+j
    groups=sight_groups(len(info),seed+7301)
    e=errors(len(info),seed)['sym']
    z=plan(len(info),seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=len(info)),rng.choice([-1.,1.],len(info))])
    for ix,key in enumerate(keys):
        x,est,air,d=relocate(info,snap,wind,CASES[key],*groups['emp'],met)
        t,s,keep=intercept(x,est,e)
        at=snap[:,CASES[key].time-FIRST,2:4]
        keep&=((at-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        f=[k,j,x[keep],air[keep],t[keep],s[keep],g[keep],z[keep],noise[keep]]
        yield ix,f,len(g)


def flights(k,j,i,n,met):
    for ix,f,size in initial(k,j,i,n,met):
        y=simulate(*f,SPECS['level'])
        yield ix,y,f[2][:,9:11],f[6],size


def stratum(k,j,i,n,met,chart,hist,images):
    out=[]
    for ix,y,w,fuel,size in flights(k,j,i,n,met):
        sb=y[:,:2]
        gray=chart.mask(*(sb@ROT).T)
        ok,light,_,bak,quiet,unseen=opportunities(y,None,fuel,gray)
        prior=ok*bak*quiet*(1-.9*light)
        tests={'baseline':prior*unseen,'noChart':prior,'halfDetection':prior*(1-.5*gray),
             'perfect':prior*(~gray),'noNear':prior*unseen*(np.minimum(y[:,2],y[:,4])>=10)}
        inside=np.stack([(abs(sb-pt)<10).all(1) for pt in PICKS.values()]+
                [(abs(sb-pt)<5).all(1) for pt in SMALL.values()]+[fuel<62,y[:,13]>0])
        cell=np.floor(sb-LO).astype(int)
        start=((cell>=0)&(cell<SHAPE)).all(1)
        flat=cell[start,0]*SHAPE[1]+cell[start,1]
        stats=[]
        for k0,(name,p) in enumerate(tests.items()):
            q=w*p[:,None]
            q/=q.sum(0)
            u=q.mean(1)
            images[ix,k0]+=np.bincount(flat,weights=u[start],minlength=np.prod(SHAPE)).reshape(SHAPE)/10
            if name=='baseline':release(hist[ix],sb,fuel,u/10)
            stats.append((inside@q).T)
        out.append(stats)
    return np.array(out),list(tests),size


def run(first=12,count=12,n=20000):
    start=time.monotonic()
    chart=Chart()
    met=a.Winds()
    OUT.mkdir(exist_ok=True,parents=True)
    for i in range(first,first+count):
        path=OUT/f'n{n}_{i}.npz'
        if path.exists():continue
        h=np.zeros((len(KEYS),len(PICKS),10,400))
        v=np.zeros((len(KEYS),5,*SHAPE))
        tables=[];total=0
        for k in FORECASTS:
            for j in (0,1):
                b,labels,num=stratum(k,j,i,n,met,chart,h,v)
                total+=num;tables.append(b)
                print('validation',i,k,j,len(b),num,round(time.monotonic()-start,1),flush=True)
        data=np.stack(tables)
        np.testing.assert_allclose(h.sum((2,3)),data[:,:,0,:,:len(PICKS)].mean((0,2)),atol=1.e-9)
        tmp=path.with_suffix('.part.npz')
        np.savez_compressed(tmp,values=data,fix=KEYS,release=h.astype('f'),h=v.astype('f'),labels=labels,
            targets=[*PICKS,*SMALL,'early','clipped'],num=total)
        tmp.replace(path)
        print('done',i,'time',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    z=p.parse_args()
    run(z.first,z.count,z.n)
