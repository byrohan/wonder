"""Geometry, convergence, analytic turns and comparison against DAWN."""
from collections import defaultdict,deque
import numpy as np
from starlines import FIRST,CASES,position,pathpop,START,gradient
from course_run import (a,SPECS,LOC,ROT,kernel,simulate,populate,relocate,
    intercept,sight_groups,errors,plan,fly)


def analytic():
    # Start headed toward b. Bank left to align with +s and fly for
    # 18 min, turn right onto -s then continue in still air until stop.
    n=200
    speed=np.linspace(115,170,n)
    x=np.zeros((n,39))
    x[:,6]=speed
    x[:,12::2]=speed[:,None]
    t=np.linspace(18.8,19.25,n)
    g=np.linspace(0,50,n)
    air=np.c_[np.zeros(n),speed]
    extra=np.zeros((n,2))
    policy=np.tile([1.,.3,8.],(n,1))
    still=np.zeros((121,20,36,2))
    for bank in [10,20,30]:
        # One quarter-circle then a half-circle. Both add +b.
        r=(speed*1852/3600)**2/(9.80665*np.tan(np.deg2rad(bank)))/1852
        distance=speed*(20+13/60+g/60-t)
        along=r+.6*speed-distance+1.5*np.pi*r
        across=speed*(t-START)+3*r
        out=np.empty((n,26))
        rc=kernel()(n,2,1,1/30,np.deg2rad(12),bank,0.,-1.,still,np.zeros(2),
                    x,t,g,policy,air,extra,out)
        assert rc==0
        diff=np.linalg.norm(out[:,:2]-np.c_[along,across],axis=1)
        print('analytic bank',bank,'max NM',diff.max())
        assert diff.max()<1.e-8
        np.testing.assert_allclose(out[:,17]*speed,r*1.5*np.pi,atol=1.e-9)


def linefit(snap):
    # Independent direct least squares for a running fix in coordinates
    # about the final epoch's DR position.
    rng=np.random.default_rng(47)
    noise=rng.normal(size=(len(snap),3))*5
    trial=[]
    for key,names in {'single':['Venus'],'jupiter':['Jupiter','Venus'],
                      'three':['Deneb','Achernar','Venus']}.items():
        q=CASES[key]
        off,angle,scale=position(q,snap,noise,5.)
        for i,path in enumerate(snap):
            mat=list(np.eye(2)/q.prior);b=[0.,0.]
            for j,body in enumerate(names):
                h=q.time+j+1-len(names)
                row=path[h-FIRST]
                vec=gradient(body,10.5+h/10,row[None,:2])[0]
                mat.append(vec/5.)
                b.append((noise[i,j]+((row[:2]-row[2:])*a.SCALE)@vec)/5.)
            direct=np.linalg.lstsq(mat,b,rcond=None)[0]
            last=path[q.time-FIRST]
            trial.append(np.linalg.norm(direct+(last[2:]-last[:2])*a.SCALE-off[i]))
    print('direct fix vs closed form',len(trial),'max NM',max(trial))
    assert max(trial)<1.e-8


def compare(key='ENE18',j=0):
    met=a.Winds()
    info,snap,wind,g=populate(key,j,73409,20000,met)
    linefit(snap[::111])
    seed=30038+j
    group=sight_groups(len(info),seed+7301)['emp']
    e=errors(len(info),seed)['sym']
    x,est,air,diag=relocate(info,snap,wind,CASES['base'],*group,met)
    t,s,use=intercept(x,est,e)
    use&=(g>=0)&(((snap[:,67-FIRST,2:]-a.H)*a.SCALE)@ROT[1]<0)
    org,minutes=pathpop(73409,key,j)
    def keys(data):
        return [v.tobytes() for v in data[:,4:11].astype('f')]
    bins=defaultdict(deque)
    for i,k in enumerate(keys(x)):bins[k].append(i)
    ii=np.array([bins[k].popleft() for k in keys(org)])
    np.testing.assert_array_equal(g[ii],minutes[:,0])
    delta=np.linalg.norm(x[ii,:2]-org[:,:2],axis=1)
    for lab,keep in [('matched',np.ones(len(ii),bool)),('after intercept',use[ii])]:
        z=delta[keep]
        print(lab,len(z),'1815 NM change p50/95/99/max',np.percentile(z,[50,95,99,100]),
            'over 0.1/1/10',[(z>q).sum().item() for q in [.1,1,10]])
    print('missing from old sample, selected',use.sum()-use[ii].sum())
    ids=np.flatnonzero(use)[::7][:4000]
    z=plan(len(x),seed+601)[ids]
    rng=np.random.default_rng(seed)
    noise=np.column_stack([rng.normal(size=len(ids)),rng.choice([-1.,1.],len(ids))])
    fields=[key,j,x[ids],air[ids],t[ids],s[ids],g[ids],z,noise]
    old=fly(x[ids],t[ids],g[ids],z,j,key,step=1/30)
    now=simulate(*fields,SPECS['jump'])
    err=abs(old-now[:,:14]).max()
    print('matched zero-bank vs old kernel',len(ids),'max diff',err)
    assert err<1.e-7
    for spec in ['level','shallow','steep','single','grow','near','none','local']:
        y=simulate(*fields,SPECS[spec])
        f=simulate(*fields,SPECS[spec],fine=True)
        d=np.linalg.norm(y[:,:2]-f[:,:2],axis=1)
        r=abs(y[:,[2,4,6,7,8,22]]-f[:,[2,4,6,7,8,22]]).max(1)
        print('refine',spec,len(d),'endpoint max NM',d.max(),'range/closest max NM',r.max())
        assert max(d.max(),r.max())<.1


if __name__=='__main__':
    analytic()
    compare()
