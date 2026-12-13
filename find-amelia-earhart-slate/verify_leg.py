"""Independent check of endpoint positions, first turns and close passes.

Uses a Python EN vector integrator and the source weather interpolator,
without the compiled kernel's time LUT. Tests equal-step integration,
half steps and an exactly solvable zero-weather specialization.
"""
import numpy as np
from morning import *
from sight import fly,errors,which,plan,kernel
from airbase import unit


def check(row,t,g,path,k,j,met,step):
    z=(row[:2]@ROT)+(OLD-CURRENT)*60*j
    f=-FORECASTS[k][1]*unit(FORECASTS[k][0])
    b=-f@ROT[1]
    u=np.sqrt(row[6]**2-b**2)
    pos=[z]
    ts=[START]
    w0=row[4:6]@ROT
    for m,vel in enumerate(row[11:].reshape(-1,2)):
        t1=min(t,START+(m+1)/12)
        z=z+(t1-ts[-1])*(vel@ROT)
        ts.append(t1)
        pos.append(z)
        if t1==t:break
    turn=z
    def wind(z,t):
        loc=CURRENT+z/60
        loc=np.clip(loc,[155,-10],[190,9])
        return met.at(min(t,24.),loc[None])[0]
    end=20+13/60+g/60
    for i,leg in enumerate(path[1:]):
        until=min(end,leg+ts[-1])
        speed=ROT[0]*u*path[0]*(-1)**i+ROT[1]*b+w0
        while ts[-1]<until:
            now=ts[-1]
            nxt=min(until,now+step)
            dt=nxt-now
            half=z+.5*dt*(speed+wind(z,now))
            z=z+dt*(speed+wind(half,now+.5*dt))
            pos.append(z)
            ts.append(nxt)
        if ts[-1]>=end:break
    assert np.isclose(end,ts[-1])
    pos=np.asarray(pos)
    def near(a):
        q=a[:-1]
        dz=np.diff(a,axis=0)
        f=np.clip(-(q*dz).sum(1)/((dz**2).sum(1)+1.e-15),0,1)
        v=q+f[:,None]*dz
        return np.linalg.norm(v,axis=1).min()
    loc=np.stack([np.interp([19.2,19+28/60,20+13/60],ts,x) for x in pos.T])
    return np.array([*(z@ROT.T),near(pos),near(pos-[-36.88,-6.57]@ROT),np.linalg.norm(pos[0]),
                     *np.linalg.norm(loc,axis=0),*(turn@ROT.T)])


def elementary():
    n=10
    z=np.zeros((n,39))
    z[:,6]=120
    z[:,11::2]=-25.
    z[:,12::2]=100.
    turns=np.linspace(18.7,19.3,n)
    v=120.*(20+13/60-turns)
    m=turns-START
    y=np.zeros((n,14))
    null=np.zeros((121,20,36,2))
    p=np.tile([1.,8.],(n,1))
    code=kernel()(n,1,.1,0.,0.,null,np.zeros(2),z,turns,np.zeros(n),p,y)
    err=np.max(abs(y[:,:2]-np.c_[v-25*m,100*m]))
    print('elementary max absolute NM',err)
    assert err<1.e-8 and code==0


if __name__=='__main__':
    elementary()
    met=a.Winds()
    for k in FORECASTS:
        for j in (0,1):
            x,f=pathpop(73409,k,j)
            e=errors(len(x),30038+j)['sym']
            t,ok=which(x,e)
            use=np.flatnonzero(ok&(f[:,0]>=0))[::333][:40]
            p=plan(len(x),30038+j+601)
            raw=tuple(v[use] for v in [x,t,f[:,0],p])
            y=fly(*raw,j,k)
            v=fly(*raw,j,k,step=.05)
            w=np.array([check(*r,k,j,met,.1) for r in zip(*raw)])
            d=np.abs(w-y[:,[0,1,2,4,5,6,7,8,9,10]])
            h=np.linalg.norm(y[:,:2]-v[:,:2],axis=1)
            print(k,j,len(w),'max abs coordinate or range diff NM',round(d.max(),6),
                  'half step max and median endpoint NM',np.round([h.max(),np.median(h)],6))
            assert d.max()<.4 and h.max()<.4
